"""How far to extend each coding exon: protection vs clinical usability of flank designs.

Designs: unit = MANE CDS, every coding exon padded by flank5 bp on its 5' side (splice
acceptor) and flank3 bp on its 3' side (splice donor), in TRANSCRIPT orientation: the strand
of every gene comes from the GENCODE v43 GTF (column 7), so on a - strand gene flank5 pads the
right (higher-coordinate) side. 7 gene sets of data/sim_ntuh/policy.json (4 NTUH WES panels +
breast / ovarian / alpha-thalassemia; the alpha-globin locus block is kept as is).

F1  genome-wide, analytic (access control is exact: R2 / chr13 leakage 0%, so an analyst sees
    exactly the authorized BED). Grid flank5 x flank3 in {0, 2, 5, 10, 20, 50}:
      authorized bp, non-CDS bp (authorized minus the flank-0 CDS of the same set)
      NA12878 genotypes exposed outside the CDS (GIAB HG001 v4.2.1 truth: het / hom)
      splice-site coverage of coding-exon junctions of the MANE transcript, per zone:
        donor +1..+2, +3..+6, +7..+8, acceptor -1..-2, -3..-12, -13..-20
      ClinVar P/LP variants of the set's genes: share inside the authorized region,
        all and non-CDS only (splice region / intronic)
      structure: atoms, access classes
F2  real data, NA12878 (1000G 30x, slice WORK/NA12878.sim7.bam covering every gene of the 7 sets),
    selected designs: cryptbam encrypt (class layout, gene-set atoms only: --no-background, the
    background does not depend on the flank), then per analyst: decrypt, sequence / coverage
    leakage into the other sets' atoms (R2 definitions), retention, and SNV / indel recall vs GIAB
    in the CDS core, the flank zone, and within 10 bp of an atom edge, against the plain BAM.

usage: python scripts/flank_eval.py --work out/real_ntuh --gtf ../gencode.v43.annotation.gtf \
         --clinvar data/disease_genes/raw/clinvar.vcf.gz [--parts F1,F2]
"""
import argparse
import bisect
import csv
import gzip
import json
import os
import re
import sys
import time

import numpy as np
import pysam

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cryptbam import c4gh, targets  # noqa: E402
from cryptbam.pipeline import encrypt  # noqa: E402
from cryptbam.regions import BACKGROUND, build_atoms, read_bed, readable  # noqa: E402
from disease_gene_sets import ALIAS as DALIAS, REGIONS  # noqa: E402
from ntuh_beds import ALIAS as NALIAS  # noqa: E402
from real_bench import intersect, merged, norm_calls, pct, sh, sim7_policy, write_bed  # noqa: E402

GRID = [0, 2, 5, 10, 20, 50]
F2_DESIGNS = [(0, 0), (5, 5), (5, 10), (10, 5), (10, 10), (20, 20), (50, 20), (50, 50)]
ZONES = {"donor_+1_+2": ("d", 1, 2), "donor_+3_+6": ("d", 3, 6), "donor_+7_+8": ("d", 7, 8),
         "acceptor_-1_-2": ("a", 1, 2), "acceptor_-3_-12": ("a", 3, 12), "acceptor_-13_-20": ("a", 13, 20)}
SETS = ["wes_pediatric_cv", "wes_hypokalemia_renal_disease", "wes_hereditary_cancer", "wes_acmg_sf_v3_2",
        "breast_cancer", "ovarian_cancer", "a-thalassemia"]


def name(f5, f3):
    return f"cds_mane_{f5}_{f3}"


def subtract(a, b):
    """a minus b (interval lists)."""
    a, b, out = merged(a), merged(b), []
    by = {}
    for c, s, e in b:
        by.setdefault(c, []).append((s, e))
    for c, s, e in a:
        cur = s
        for bs, be in by.get(c, []):
            if be <= cur or bs >= e:
                continue
            if bs > cur:
                out.append((c, cur, bs))
            cur = max(cur, be)
            if cur >= e:
                break
        if cur < e:
            out.append((c, cur, e))
    return out


def bp(iv):
    return sum(e - s for _, s, e in iv)


class Points:
    """Sorted positions per contig; count how many fall in a list of intervals."""
    def __init__(self, rows):
        self.by = {}
        for c, p, *rest in rows:
            self.by.setdefault(c, []).append((p, *rest))
        for c in self.by:
            self.by[c].sort()
            self.by[c] = (np.array([x[0] for x in self.by[c]]), self.by[c])

    def inside(self, iv):
        out = []
        for c, s, e in merged(iv):
            if c not in self.by:
                continue
            pos, rows = self.by[c]
            out += rows[bisect.bisect_left(pos, s):bisect.bisect_left(pos, e)]
        return out


# ---- gene sets -------------------------------------------------------------------------------
def gene_lists():
    """set -> [gene keys for targets.read_gtf] (same sources as ntuh_exon_beds / disease_gene_sets)."""
    D = f"{ROOT}/data/ntuh_panels"
    ids = {r["gene"]: r["ensembl_id"] for r in csv.DictReader(open(f"{D}/genes_grch38.tsv"), delimiter="\t")}
    out = {}
    for p in csv.DictReader(open(f"{D}/panels.tsv", encoding="utf-8"), delimiter="\t"):
        if p["panel_id"] in SETS:
            out[p["panel_id"]] = [ids[NALIAS.get(g, g)] for g in dict.fromkeys(p["genes"].split(","))
                                  if NALIAS.get(g, g) in ids]
    for r in csv.DictReader(open(f"{ROOT}/data/disease_genes/gene_sets.tsv", encoding="utf-8"), delimiter="\t"):
        if r["location_grch38"] != "not in GTF":
            out.setdefault(r["set"], []).append(DALIAS.get(r["gene"], r["gene"]))
    return out


def design_beds(gtf_genes, lists, f5, f3, od):
    """Write od/<set>.bed for one flank design; returns {set: intervals}."""
    os.makedirs(od, exist_ok=True)
    out = {}
    for s in SETS:
        path = f"{od}/{s}.bed"
        targets.write_bed(path, gtf_genes, lists[s], unit="cds", transcripts="mane", flank5=f5, flank3=f3)
        with open(path, "a") as f:
            for c, a, b, label in REGIONS.get(s, []):
                f.write(f"{c}\t{a}\t{b}\t{label}\n")
        out[s] = list(read_bed(path))
    return out


def junctions(gtf_genes, keys):
    """Splice-site positions (0-based) of coding-exon junctions of the MANE transcript, per zone."""
    z = {k: [] for k in ZONES}
    for k in keys:
        g = gtf_genes.get(k.split(".")[0])
        if not g:
            continue
        tx = targets.pick_transcripts(g, "mane")
        if not tx:
            continue
        t = tx[0]
        ex = sorted(t["exon"])
        cds = t["cds"]
        coding = [any(cs < e and ce > s for cs, ce in cds) for s, e in ex]
        for i in range(len(ex) - 1):
            if not (coding[i] or coding[i + 1]):
                continue
            s, e = ex[i][1], ex[i + 1][0]           # intron [s, e)
            if e - s < 40:
                continue
            for zn, (side, lo, hi) in ZONES.items():
                for k2 in range(lo, hi + 1):
                    if (side == "d") == (g["strand"] == "+"):
                        p = s + k2 - 1                  # + strand donor / - strand acceptor: intron start side
                    else:
                        p = e - k2                      # + strand acceptor / - strand donor: intron end side
                    z[zn].append((g["chrom"], p))
    return z


def clinvar_plp(path, genes):
    """P/LP short variants (pos 0-based, gene, molecular consequence) of the given gene symbols."""
    rows = []
    for line in gzip.open(path, "rt"):
        if line[0] == "#" or "athogenic" not in line:
            continue
        f = line.split("\t", 8)
        info = dict(x.split("=", 1) for x in f[7].split(";") if "=" in x)
        sig = info.get("CLNSIG", "")
        if not re.match(r"^(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)", sig) or "Conflicting" in sig:
            continue
        gs = {x.split(":")[0] for x in info.get("GENEINFO", "").split("|") if x}
        if not gs & genes or len(f[3]) > 50 or len(f[4]) > 50:
            continue
        rows.append(("chr" + f[0], int(f[1]) - 1, gs, info.get("MC", "")))
    return rows


# ---- F1 ---------------------------------------------------------------------------------------
def f1(W, gtf, clinvar, R):
    lists = gene_lists()
    allkeys = {k for v in lists.values() for k in v}
    t = time.time()
    gtf_genes = targets.read_gtf(gtf, allkeys)
    for g in list(gtf_genes.values()):      # a gene asked for by Ensembl id (NTUH) AND by symbol (disease sets)
        gtf_genes.setdefault(g["name"], g)  # is stored under its id only: make the symbol find it too
    # strand sanity: BRCA1 is on the - strand in GENCODE; flank5 must pad its RIGHT side
    b1 = next(g for g in gtf_genes.values() if g["name"] == "BRCA1")
    cds0 = sorted(targets.gene_targets(b1, "cds", "mane"))[3]
    cds510 = sorted(targets.gene_targets(b1, "cds", "mane", flank5=5, flank3=10))[3]
    R["strand_check"] = {"gene": "BRCA1", "strand": b1["strand"], "cds_exon": cds0, "flank5_5_flank3_10": cds510,
                         "left_pad": cds0[0] - cds510[0], "right_pad": cds510[1] - cds0[1]}
    assert b1["strand"] == "-" and cds0[0] - cds510[0] == 10 and cds510[1] - cds0[1] == 5, R["strand_check"]
    # reproduces the existing cds_mane_20 BEDs?
    chk = design_beds(gtf_genes, lists, 20, 20, f"{W}/flank/beds/{name(20, 20)}")
    pol = sim7_policy("cds_mane_20")
    R["reproduces_cds_mane_20"] = {s: merged(chk[s]) == merged(read_bed(pol["gene_sets"][s]["bed"])) for s in SETS}

    giab = f"{W}/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    truth = Points((r.chrom, r.pos - 1, "het" if None in r.samples[0]["GT"] or len(set(r.samples[0]["GT"])) > 1
                    else "hom") for r in pysam.VariantFile(giab))
    conf = merged(read_bed(f"{W}/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed"))
    symbols = {s: {gtf_genes[k.split(".")[0]]["name"] for k in lists[s] if k.split(".")[0] in gtf_genes} for s in SETS}
    plp_rows = clinvar_plp(clinvar, set().union(*symbols.values())) if clinvar else []
    plp = {s: Points((c, p, gs, mc) for c, p, gs, mc in plp_rows if gs & symbols[s]) for s in SETS}
    plp_spl = {s: Points((c, p, gs, mc) for c, p, gs, mc in plp_rows if gs & symbols[s] and "splice" in mc) for s in SETS}
    R["clinvar_plp_short_variants_in_set_genes"] = {s: sum(len(v[1]) for v in plp[s].by.values()) for s in SETS}
    junc = {s: {zn: Points((c, p) for c, p in pts) for zn, pts in junctions(gtf_genes, lists[s]).items()} for s in SETS}
    R["F1_setup_s"] = round(time.time() - t, 1)

    base = design_beds(gtf_genes, lists, 0, 0, f"{W}/flank/beds/{name(0, 0)}")
    contigs = [(l.split("\t")[0], int(l.split("\t")[1])) for l in open(f"{W}/GRCh38.fa.fai")][:25]
    genome = [(c, 0, n) for c, n in contigs]
    plp_noncds = {s: len(plp[s].inside(subtract(genome, base[s]))) for s in SETS}
    rows = {}
    for f5 in GRID:
        for f3 in GRID:
            beds = design_beds(gtf_genes, lists, f5, f3, f"{W}/flank/beds/{name(f5, f3)}")
            row = {"flank5_acceptor": f5, "flank3_donor": f3, "sets": {}}
            for s in SETS:
                a, core = merged(beds[s]), merged(base[s])
                extra = subtract(a, core)
                x = {"authorized_bp": bp(a), "non_cds_bp": bp(extra),
                     "giab_eval_bp_non_cds": bp(intersect(extra, conf))}
                v = truth.inside(extra)
                x["na12878_variants_non_cds"] = len(v)
                x["na12878_het_non_cds"] = sum(1 for r in v if r[1] == "het")
                for zn, pts in junc[s].items():
                    tot = sum(len(v[1]) for v in pts.by.values())
                    x[f"splice_{zn}_pct"] = pct(len(pts.inside(a)), tot)
                if plp_rows:
                    n_all = R["clinvar_plp_short_variants_in_set_genes"][s]
                    n_spl = sum(len(v[1]) for v in plp_spl[s].by.values())
                    x["clinvar_plp_total"] = n_all
                    x["clinvar_plp_covered_pct"] = pct(len(plp[s].inside(a)), n_all)
                    x["clinvar_plp_non_cds_total"] = plp_noncds[s]
                    x["clinvar_plp_non_cds_covered"] = len(plp[s].inside(extra))
                    x["clinvar_plp_non_cds_covered_pct"] = pct(x["clinvar_plp_non_cds_covered"], plp_noncds[s])
                    x["clinvar_plp_splice_total"] = n_spl
                    x["clinvar_plp_splice_covered_pct"] = pct(len(plp_spl[s].inside(a)), n_spl)
                row["sets"][s] = x
            atoms = build_atoms({s: f"{W}/flank/beds/{name(f5, f3)}/{s}.bed" for s in SETS}, contigs, lambda *z: None)
            row["atoms"] = len(atoms)
            row["gene_set_atoms"] = sum(1 for a in atoms if a.cls != BACKGROUND)
            row["classes"] = len({a.cls for a in atoms})
            tot = {k: sum(v[k] for v in row["sets"].values() if v.get(k) is not None)
                   for k in ("authorized_bp", "non_cds_bp", "na12878_variants_non_cds", "na12878_het_non_cds")}
            row["sum_over_sets"] = tot
            rows[name(f5, f3)] = row
            print(name(f5, f3), tot, row["atoms"], flush=True)
    R["F1"] = rows


# ---- F2 ---------------------------------------------------------------------------------------
def edge_zone(atoms_iv, d=10):
    return merged([(c, max(0, s - d), s + d) for c, s, e in atoms_iv] + [(c, max(0, e - d), e + d) for c, s, e in atoms_iv])


def recall(truth, got, iv):
    tt = Points([(c, p - 1, (c, p, r, a, k)) for c, p, r, a, k in truth])      # VCF POS is 1-based
    gg = Points([(c, p - 1, (c, p, r, a, k)) for c, p, r, a, k in got])
    out = {}
    for t in ("snv", "indel"):
        T = {r[1] for r in tt.inside(iv) if r[1][4] == t}
        G = {r[1] for r in gg.inside(iv) if r[1][4] == t}
        out[t] = {"truth": len(T), "called": len(G), "tp": len(T & G), "recall_pct": pct(len(T & G), len(T)),
                  "precision_pct": pct(len(T & G), len(G))}
    return out


def f2(W, ref, R, designs):
    bam = f"{W}/NA12878.sim7.bam"
    K = f"{W}/keys_sim7"
    universe = merged(list(read_bed(f"{W}/union7.bed")))
    conf = merged(read_bed(f"{W}/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.bed"))
    truthv = f"{W}/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    base = {s: merged(read_bed(f"{W}/flank/beds/{name(0, 0)}/{s}.bed")) for s in SETS}
    out = R.setdefault("F2", {})
    for f5, f3 in designs:
        dn = name(f5, f3)
        od = f"{W}/flank/run/{dn}"
        os.makedirs(od, exist_ok=True)
        pol = sim7_policy("cds_mane_20", K)
        for s in SETS:
            pol["gene_sets"][s]["bed"] = f"{W}/flank/beds/{dn}/{s}.bed"
        t = time.time()
        encrypt(bam, pol, f"{od}/cb", log=lambda *a: None, layout="class", background=False, tmpdir=od)
        res = {"flank5_acceptor": f5, "flank3_donor": f3, "encrypt_s": round(time.time() - t, 1),
               "reads_MB": round(os.path.getsize(f"{od}/cb.bam.c4gh") / 2**20, 2),
               "depth_MB": round(os.path.getsize(f"{od}/cb.depth.c4gh") / 2**20, 2)}
        for suf in ("bam", "depth"):
            res[f"{suf}_header_packets"] = int.from_bytes(open(f"{od}/cb.{suf}.c4gh", "rb").read(16)[12:16], "little")
        b = pysam.AlignmentFile(bam)
        atoms = [a for a in build_atoms({s: g["bed"] for s, g in pol["gene_sets"].items()},
                                        [(c, n) for c, n in zip(b.references, b.lengths)], lambda *z: None)
                 if a.cls != BACKGROUND]
        res["gene_set_atoms"] = len(atoms)
        clipped = [(c, s, e, a.cls) for a in atoms for c, s, e in intersect([(a.contig, a.start, a.end)], universe)]
        write_bed([x[:3] for x in clipped], f"{od}/atoms.bed")
        orig = [tuple(map(int, l.split("\t")[-2:])) for l in sh(f"samtools bedcov -d 1 {od}/atoms.bed {bam}").splitlines()]
        classes = sorted({a.cls for a in atoms})
        rows = {}
        for who, r in pol["recipients"].items():
            if not r.get("reads") or "*" in r["reads"]:
                continue
            cl = readable(r["reads"], classes, False)
            allow = [x[3] in cl for x in clipped]
            v = f"{od}/{who}.bam"
            t = time.time()
            with open(f"{od}/cb.bam.c4gh", "rb") as f, open(v + ".raw", "wb") as o:
                c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/{who}.sec"))
            dt = time.time() - t
            sh(f"samtools sort --no-PG -@4 -o {v} {v}.raw && samtools index {v} && rm {v}.raw")
            cov = [tuple(map(int, l.split("\t")[-2:])) for l in sh(f"samtools bedcov -d 1 {od}/atoms.bed {v}").splitlines()]
            o_out_b = sum(o[0] for o, k in zip(orig, allow) if not k)
            o_out_p = sum(o[1] for o, k in zip(orig, allow) if not k)
            o_in_p = sum(o[1] for o, k in zip(orig, allow) if k)
            s_set = r["reads"][0]
            auth = merged([x[:3] for x, k in zip(clipped, allow) if k])
            ev = intersect(auth, conf)
            bed = write_bed(ev, f"{od}/eval_{who}.bed")
            truth = norm_calls(f"bcftools view -T {bed} {truthv}", ref, f"{od}/truth_{who}.vcf.gz")
            calls = {}
            for sch, src in (("plain", bam), ("cryptbam", v)):
                calls[sch] = norm_calls(f"bcftools mpileup -f {ref} -T {bed} -a AD,DP {src} 2>/dev/null | bcftools call -mv",
                                        ref, f"{od}/{sch}_{who}.vcf.gz")
            core = intersect(ev, base[s_set])
            flank = subtract(ev, base[s_set])
            edge = intersect(ev, edge_zone(auth))
            row = {"set": s_set, "decrypt_s": round(dt, 2), "authorized_bp": bp(auth), "eval_bp": bp(ev),
                   "seq_leak_pct": pct(sum(c[0] for c, k in zip(cov, allow) if not k), o_out_b),
                   "cov_leak_pct": pct(sum(c[1] for c, k in zip(cov, allow) if not k), o_out_p),
                   "retention_pct": pct(sum(c[1] for c, k in zip(cov, allow) if k), o_in_p)}
            for zn, iv in (("cds_core", core), ("flank_zone", flank), ("edge_10bp", edge), ("all", ev)):
                row[zn] = {"bp": bp(iv), **{sch: recall(truth, calls[sch], iv) for sch in calls}}
            rows[who] = row
            print(dn, who, {k: row[k] for k in ("seq_leak_pct", "cov_leak_pct", "retention_pct")},
                  "flank snv", row["flank_zone"]["cryptbam"]["snv"], flush=True)
            for x in os.listdir(od):
                if x.startswith(who + ".bam"):
                    os.remove(f"{od}/{x}")
        res["analysts"] = rows
        out[dn] = res
        for x in ("cb.bam.c4gh", "cb.depth.c4gh"):
            os.remove(f"{od}/{x}")
        save(R)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--clinvar")
    ap.add_argument("--parts", default="F1,F2")
    ap.add_argument("--json")
    a = ap.parse_args()
    W = os.path.abspath(a.work)
    path = a.json or f"{W}/flank_eval.json"
    R = json.load(open(path)) if os.path.exists(path) else {}
    R["_path"] = path
    if "F1" in a.parts:
        f1(W, a.gtf, a.clinvar, R)
        save(R)
    if "F2" in a.parts:
        f2(W, f"{W}/GRCh38.fa", R, F2_DESIGNS)
    save(R)


def save(R):
    json.dump({k: v for k, v in R.items() if k != "_path"}, open(R["_path"], "w"), indent=1)


if __name__ == "__main__":
    main()
