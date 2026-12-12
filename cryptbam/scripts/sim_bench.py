#!/usr/bin/env python3
"""Synthetic-simulation benchmark for the 7 gene sets of data/sim_ntuh/policy.json (4 NTUH WES panels +
expanded breast / ovarian / alpha-thalassemia sets): plain BAM vs standard Crypt4GH vs cryptbam.

  A  one simulated sample (scripts/simulate_panels.py, seed 7, every CNV): per analyst sequence /
     coverage / mate / metadata leakage and retention; CNV inference from depth and allele balance;
     depth ratio of every CNV; SNV / indel recall against the simulation truth; time and size.
  B  N simulated samples (seeds 100.., even = with the BRCA1 deletion): what the file size (outsider) or
     the edit list (insider without BRCA1 access) reveals. B1 equal depth, B2 depth 30 x U(0.85, 1.0).
  P  encryption cost of three code versions on sample A: the committed version (git HEAD, before the
     merge), the teammate's optimised version, and the merged version (genomic and class layout):
     wall time and peak RSS (/usr/bin/time -v), plus decryption time with and without seeking.

usage: python scripts/sim_bench.py --work out/sim_ntuh --ref GRCh38.fa [--parts A,B,P] [--samples 8]
       [--teammate DIR (the teammate's cryptbam package dir, for P)]
Writes WORK/sim_bench.json. Keys go to WORK/keys (never in the repo).
"""
import argparse
import bisect
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np
import pysam

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from cryptbam import c4gh  # noqa: E402
from cryptbam.pipeline import encrypt, load_policy  # noqa: E402
from cryptbam.regions import BACKGROUND, read_bed, readable  # noqa: E402
from real_bench import (atoms_of, auc, bedcov, decrypt, intersect, keys_for, merged,  # noqa: E402
                        norm_calls, pct, sh, write_bed)

POLICY = f"{ROOT}/data/sim_ntuh/policy.json"
quiet = lambda *_: None  # noqa: E731


def simulate(ref, od, seed, extra=""):
    if not os.path.exists(f"{od}/sample.bam.bai"):
        sh(f"python {ROOT}/scripts/simulate_panels.py --ref {ref} --outdir {od} --seed {seed} {extra}")
    return f"{od}/sample.bam"


def standard(bam, pol, out):
    with open(out, "wb") as f:      # one key, every recipient gets the whole file
        c4gh.write(f, [("all", b"\0" + open(bam, "rb").read())], {"all": os.urandom(32)},
                   [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])


def packets(path):
    return int.from_bytes(open(path, "rb").read(16)[12:16], "little")


def analysts(pol):
    return [n for n, r in pol["recipients"].items() if r.get("reads") and r["reads"] != ["*"]]


def cnv_list(sd):
    out = []
    for line in open(f"{sd}/truth_cnv.bed"):
        f = line.rstrip("\n").split("\t")
        out.append({"contig": f[0], "start": int(f[1]), "end": int(f[2]), "kind": f[3], "name": f[5]})
    return out


def sum_cov(bam, iv, path):
    """Total depth and bp over intervals (samtools bedcov)."""
    if not iv:
        return 0, 0
    cov = bedcov(bam, write_bed(iv, path))
    return sum(x[0] for x in cov), sum(e - s for _, s, e in iv)


def bdg_sum(bdg, iv):
    tot = 0
    by = {}
    for c, s, e in iv:
        by.setdefault(c, []).append((s, e))
    for line in open(bdg):
        f = line.split("\t")
        if line[0] == "#" or len(f) != 4 or f[0] not in by:
            continue
        a, b, v = int(f[1]), int(f[2]), float(f[3])
        for s, e in by[f[0]]:
            if a < e and b > s:
                tot += (min(b, e) - max(a, s)) * v
    return tot


def ratio(tot_in, bp_in, tot_out, bp_out):
    return round((tot_in / bp_in) / (tot_out / bp_out), 3) if bp_in and bp_out and tot_out else None


# ---- A ----------------------------------------------------------------------------------
def part_a(W, ref, R):
    sd = f"{W}/A"
    bam = simulate(ref, sd, 7)
    od = f"{sd}/enc"
    os.makedirs(od, exist_ok=True)
    pol = load_policy(POLICY)
    K = f"{W}/keys"
    keys_for(pol, K)
    sim = json.load(open(f"{sd}/sim_params.json"))
    res = {"sim_params": sim, "input_MB": round(os.path.getsize(bam) / 2**20, 2),
           "input_reads": int(sh(f"samtools view -c {bam}").strip())}
    t = time.time()
    standard(bam, pol, f"{od}/standard.c4gh")
    res["standard"] = {"encrypt_s": round(time.time() - t, 2), "MB": round(os.path.getsize(f"{od}/standard.c4gh") / 2**20, 2),
                       "header_packets": packets(f"{od}/standard.c4gh")}
    t = time.time()
    encrypt(bam, pol, f"{od}/cb", log=quiet, layout="class")
    res["cryptbam"] = {"layout": "class", "encrypt_s": round(time.time() - t, 2),
                       "reads_MB": round(os.path.getsize(f"{od}/cb.bam.c4gh") / 2**20, 2),
                       "depth_MB": round(os.path.getsize(f"{od}/cb.depth.c4gh") / 2**20, 2),
                       "bam_header_packets": packets(f"{od}/cb.bam.c4gh"),
                       "depth_header_packets": packets(f"{od}/cb.depth.c4gh")}
    res["outsider_opens"] = {s: decrypt(f"{od}/{f}", f"{K}/outsider.sec", f"{od}/x.bam") is not None
                             for s, f in (("standard", "standard.c4gh"), ("cryptbam", "cb.bam.c4gh"))}
    # leakage, measured inside the simulation windows (where the original has data)
    universe = merged(list(read_bed(f"{sd}/windows.bed")))
    atoms = atoms_of(pol, bam)
    clipped = [(c, s, e, a.cls) for a in atoms for c, s, e in intersect([(a.contig, a.start, a.end)], universe)]
    write_bed([x[:3] for x in clipped], f"{od}/atoms.bed")
    orig = bedcov(bam, f"{od}/atoms.bed")
    classes = sorted({a.cls for a in atoms if a.labels})
    views, allowed, rows = {}, {}, {}
    for name, r in pol["recipients"].items():
        if not r.get("reads"):
            continue
        cl = readable(r["reads"], classes + [BACKGROUND], r.get("background", False))
        allow = [x[3] in cl for x in clipped]
        t = time.time()
        v = decrypt(f"{od}/cb.bam.c4gh", f"{K}/{name}.sec", f"{od}/{name}.bam")
        dt = time.time() - t
        views[name] = v
        cov = bedcov(v, f"{od}/atoms.bed")
        allowed[name] = merged([x[:3] for x, k in zip(clipped, allow) if k])
        starts = {}
        for c, s, e in allowed[name]:
            starts.setdefault(c, []).append((s, e))
        b = pysam.AlignmentFile(v)
        mates = n_reads = 0
        for rd in b.fetch(until_eof=True):
            n_reads += 1
            if rd.is_paired and not rd.mate_is_unmapped and \
                    not any(s <= rd.next_reference_start < e for s, e in starts.get(rd.next_reference_name, [])):
                mates += 1
        hdr = str(b.header)
        o_out_b = sum(o[0] for o, k in zip(orig, allow) if not k)
        o_out_p = sum(o[1] for o, k in zip(orig, allow) if not k)
        o_in_p = sum(o[1] for o, k in zip(orig, allow) if k)
        rows[name] = {"role": r.get("role", ""), "gene_sets": r["reads"], "classes": len(cl),
                      "authorized_bp": sum(e - s for _, s, e in allowed[name]), "reads": n_reads,
                      "decrypt_sort_index_s": round(dt, 2),
                      "seq_leak_pct": pct(sum(c[0] for c, k in zip(cov, allow) if not k), o_out_b),
                      "cov_leak_pct": pct(sum(c[1] for c, k in zip(cov, allow) if not k), o_out_p),
                      "outside_bases_original": o_out_b, "outside_positions_original": o_out_p,
                      "mate_leak": mates, "metadata": "CL:" in hdr or "@CO" in hdr,
                      "retention_pct": pct(sum(c[1] for c, k in zip(cov, allow) if k), o_in_p),
                      "authorized_positions_original": o_in_p}
    # plain BAM = what a standard Crypt4GH insider decrypts
    hdr = str(pysam.AlignmentFile(bam).header)
    pm = sum(1 for rd in pysam.AlignmentFile(bam).fetch(until_eof=True) if rd.is_paired and rd.next_reference_start >= 0)
    res["standard_insider"] = {"seq_leak_pct": 100.0, "cov_leak_pct": 100.0, "paired_reads_with_mate_position": pm,
                               "metadata": "CL:" in hdr or "@CO" in hdr}
    res["analysts"] = rows
    bdg = decrypt(f"{od}/cb.depth.c4gh", f"{K}/cnv_analyst.sec", f"{od}/cnv.bdg")
    res["inference"] = inference(sd, od, bam, pol, views, allowed, bdg, ref)
    R["A"] = res


def inference(sd, od, bam, pol, views, allowed, bdg, ref):
    """CNV from depth / allele balance, per-CNV depth ratios, variant recall."""
    cnvs = cnv_list(sd)
    universe = merged(list(read_bed(f"{sd}/windows.bed")))
    tgt = intersect(merged([t for g in pol["gene_sets"].values() for t in read_bed(g["bed"])]), universe)
    units = [u for u in tgt if u[2] - u[1] >= 60]                      # target intervals scored for CNV
    lab = [any(c["contig"] == u[0] and c["start"] < u[2] and c["end"] > u[1] for c in cnvs) for u in units]
    write_bed(units, f"{od}/units.bed")

    def unit_depth(b):
        return np.array([x[0] / (e - s) for x, (_, s, e) in zip(bedcov(b, f"{od}/units.bed"), units)], float)

    def score(d):
        return np.abs(np.log2((d / np.median(d[d > 0]) + .5) / 1.5)) if (d > 0).any() else np.zeros(len(d))
    plain_d = unit_depth(bam)
    bd = []
    by = {}
    for line in open(bdg):
        f = line.split("\t")
        if line[0] != "#" and len(f) == 4:
            by.setdefault(f[0], []).append((int(f[1]), int(f[2]), float(f[3])))
    for c, s, e in units:
        bd.append(sum((min(b, e) - max(a, s)) * v for a, b, v in by.get(c, []) if a < e and b > s) / (e - s))
    bd = np.array(bd, float)
    res = {"units": len(units), "units_with_cnv": int(sum(lab)), "unit_rule": "target intervals (CDS +-20) >= 60 bp",
           "score": "|log2((unit depth / median unit depth + .5) / 1.5)|",
           "all_units": {"plain": auc(lab, score(plain_d)), "cnv_analyst_depth_file": auc(lab, score(bd))},
           "per_analyst": {}}
    truth_snps = [l.rstrip("\n").split("\t") for l in open(f"{sd}/truth_variants.tsv") if l[0] != "#"]
    truth_snps = [(c, int(p), r, a, gt) for c, p, r, a, gt, t in truth_snps if t == "SNP" and gt in ("1|0", "0|1")]
    pooled = {"plain": ([], []), "cryptbam": ([], [])}
    pooled_af = {"plain": ([], []), "cryptbam": ([], [])}
    for n in analysts(pol):
        own = set(intersect(units, allowed[n]))
        idx = [i for i, u in enumerate(units) if tuple(u) in own]
        y = [lab[i] for i in idx]
        row = {"units": len(idx), "units_with_cnv": int(sum(y))}
        starts = {}
        for i in idx:
            starts.setdefault(units[i][0], []).append(units[i][1:])
        for v in starts.values():
            v.sort()
        my_snps = []
        for snp in truth_snps:
            iv = starts.get(snp[0], [])
            j = bisect.bisect_right(iv, (snp[1], float("inf"))) - 1
            if j >= 0 and iv[j][0] <= snp[1] < iv[j][1]:
                my_snps.append(snp)
        for sch, b in (("plain", bam), ("cryptbam", views[n])):
            d = unit_depth(b)[idx]
            sc = score(d)
            row[f"depth_auroc_{sch}"] = auc(y, sc)
            pooled[sch][0].extend(y)
            pooled[sch][1].extend(sc.tolist())
            # allele balance at het SNPs in the analyst's units, outside deletions; positive = in a duplication
            a = pysam.AlignmentFile(b)
            yy, xx = [], []
            for c, p, r, alt, gt in my_snps:
                cn = [x["kind"] for x in cnvs if x["contig"] == c and x["start"] <= p < x["end"]]
                if "het_del" in cn:
                    continue
                cov = a.count_coverage(c, p, p + 1, quality_threshold=0)
                tot = sum(x[0] for x in cov)
                if tot:
                    yy.append("dup" in cn)
                    xx.append(abs(cov["ACGT".index(alt)][0] / tot - .5))
            row[f"allele_auroc_{sch}"] = auc(yy, xx)
            row["het_snps"], row["het_snps_in_dup"] = len(yy), int(sum(yy))
            pooled_af[sch][0].extend(yy)
            pooled_af[sch][1].extend(xx)
        res["per_analyst"][n] = row
    res["pooled_over_analysts"] = {f"depth_auroc_{s}": auc(*v) for s, v in pooled.items()}
    res["pooled_over_analysts"].update({f"allele_auroc_{s}": auc(*v) for s, v in pooled_af.items()})
    res["pooled_over_analysts"].update(n=len(pooled["plain"][0]), positives=int(sum(pooled["plain"][0])),
                                       allele_n=len(pooled_af["plain"][0]), allele_positives=int(sum(pooled_af["plain"][0])))
    res["cnv_ratios"] = cnv_ratios(sd, od, bam, pol, views, allowed, bdg, cnvs, units)
    res["variants"] = variant_recall(sd, od, bam, pol, views, allowed, cnvs, ref)
    return res


def cnv_ratios(sd, od, bam, pol, views, allowed, bdg, cnvs, units):
    """Depth over the CNV / depth over its flanks, on the positions each viewer can see.
    Flanks: whole-region CNVs -> 25 kb on both sides (inside the simulation windows);
    exon CNVs -> the other target intervals of the same gene."""
    universe = merged(list(read_bed(f"{sd}/windows.bed")))
    visible = intersect(merged([t for g in pol["gene_sets"].values() for t in read_bed(g["bed"])]), universe)
    rows = []
    for x in cnvs:
        c, s, e = x["contig"], x["start"], x["end"]
        m = re.match(r"(\w+?)_(del|dup)$", x["name"])
        gene = m.group(1) if m else ""
        gene_t = [(cc, a, b) for g in pol["gene_sets"].values() for cc, a, b, *nm in
                  ((l.split()[0], int(l.split()[1]), int(l.split()[2]), *(l.split()[3:4])) for l in open(g["bed"]) if l.strip())
                  if nm and nm[0] == gene]
        if x["name"] in ("BRCA1_del", "BRCA2_dup", "SEA_del", "background_del"):
            inside = intersect([(c, s, e)], universe)
            flank = intersect([(c, s - 25000, s), (c, e, e + 25000)], universe)
        else:
            gt = merged(gene_t)
            inside = intersect(gt, [(c, s, e)])
            flank = [t for t in gt if not intersect([t], [(c, s, e)])]
        row = {"cnv": x["name"], "kind": x["kind"], "region": f"{c}:{s}-{e}", "expected": .5 if x["kind"] == "het_del" else 1.5,
               "inside_bp": sum(b - a for _, a, b in inside), "flank_bp": sum(b - a for _, a, b in flank),
               "plain": ratio(*sum_cov(bam, inside, f"{od}/in.bed"), *sum_cov(bam, flank, f"{od}/fl.bed"))}
        readers = {}
        for n in analysts(pol) + ["owner"]:
            ins, fl = intersect(inside, allowed[n]), intersect(flank, allowed[n])
            if ins and fl:
                readers[n] = ratio(*sum_cov(views[n], ins, f"{od}/in.bed"), *sum_cov(views[n], fl, f"{od}/fl.bed"))
        row["cryptbam_readers"] = readers or "no analyst can read both the CNV and its flanks"
        ins, fl = intersect(inside, visible), intersect(flank, visible)   # the depth file covers gene-set targets only
        row["cnv_analyst_depth_file"] = ratio(bdg_sum(bdg, ins), sum(b - a for _, a, b in ins),
                                              bdg_sum(bdg, fl), sum(b - a for _, a, b in fl)) if ins and fl else None
        rows.append(row)
    return rows


def variant_recall(sd, od, bam, pol, views, allowed, cnvs, ref):
    """SNV / indel recall and precision inside each analyst's own gene-set targets (CNVs +-200 bp excluded),
    bcftools mpileup | call -mv, both sides normalised (bcftools norm -m-any), exact (chrom, pos, ref, alt)."""
    out = {}
    excl = [(x["contig"], x["start"] - 200, x["end"] + 200) for x in cnvs]
    universe = merged(list(read_bed(f"{sd}/windows.bed")))
    for n in analysts(pol):
        own = merged([t for g in pol["recipients"][n]["reads"] for t in read_bed(pol["gene_sets"][g]["bed"])])
        ev = intersect(intersect(own, allowed[n]), universe)
        ev = [t for t in ev if not intersect([t], excl)]
        bed = write_bed(ev, f"{od}/eval_{n}.bed")
        truth = norm_calls(f"bcftools view -T {bed} {sd}/truth.vcf.gz", ref, f"{od}/truth_{n}.vcf.gz")
        row = {"eval_bp": sum(e - s for _, s, e in ev)}
        for sch, b in (("plain", bam), ("cryptbam", views[n])):
            got = norm_calls(f"bcftools mpileup -f {ref} -T {bed} -a AD,DP {b} 2>/dev/null | bcftools call -mv",
                             ref, f"{od}/{sch}_{n}.vcf.gz")
            for t in ("snv", "indel"):
                tt = {x for x in truth if x[4] == t}
                gg = {x for x in got if x[4] == t}
                row[f"{sch}_{t}"] = {"truth": len(tt), "called": len(gg), "tp": len(tt & gg),
                                     "recall_pct": pct(len(tt & gg), len(tt)), "precision_pct": pct(len(tt & gg), len(gg))}
        out[n] = row
    return out


# ---- B ----------------------------------------------------------------------------------
def part_b(W, ref, R, n, jitter):
    tag = "B2" if jitter else "B1"
    pol = load_policy(POLICY)
    K = f"{W}/keys"
    keys_for(pol, K)
    other = "pediatric_cv_analyst"          # insider without BRCA1 access
    brca1 = [t for t in read_bed(pol["gene_sets"]["breast_cancer"]["bed"]) if t[0] == "chr17" and 43044000 < t[1] < 43126000]
    dele = ("chr17", 43070000, 43080000)
    ins = merged(intersect(brca1, [dele]))
    out = [t for t in merged(brca1) if not intersect([t], [dele])]
    rng = np.random.default_rng(7)
    feats = {k: [] for k in ("standard_outsider_size", "cb10_reads_outsider_size", "cb10_depth_outsider_size",
                             "cb10_other_insider_skipped_bytes", "cb10realbg_reads_outsider_size",
                             "cb10realbg_other_insider_skipped_bytes", "cb0_reads_outsider_size",
                             "cb0_other_insider_skipped_bytes",
                             "plain_insider_brca1_exon_ratio", "cb10_breast_analyst_brca1_exon_ratio")}
    y, depths = [], []
    for i in range(n):
        has = i % 2 == 0
        dp = round(30 * rng.uniform(.85, 1.0), 2) if jitter else 30
        depths.append(dp)
        sd = f"{W}/{tag}/s{i}"
        bam = simulate(ref, sd, 100 + i, f"--depth {dp}" + ("" if has else " --skip-cnv BRCA1_del"))
        y.append(int(has))
        standard(bam, pol, f"{sd}/std.c4gh")
        feats["standard_outsider_size"].append(os.path.getsize(f"{sd}/std.c4gh"))
        # cb10: gene sets and background scaled to K=10; cb10realbg: background keeps real reads;
        # cb0: real reads everywhere. Background limited to the simulation windows (= capture kit).
        scope = f"{W}/{tag}/s0/windows.bed"
        for k, bgk in ((10, 10), ("10realbg", 0), (0, 0)):
            pk = load_policy(POLICY, {g: 10 if k else 0 for g in pol["gene_sets"]})
            keys_for(pk, K)
            encrypt(bam, pk, f"{sd}/cb{k}", log=quiet, layout="class", background_depth=bgk, scope=scope, jobs=8)
            feats[f"cb{k}_reads_outsider_size"].append(os.path.getsize(f"{sd}/cb{k}.bam.c4gh"))
            if k == 10:
                feats["cb10_depth_outsider_size"].append(os.path.getsize(f"{sd}/cb{k}.depth.c4gh"))
            with open(f"{sd}/cb{k}.bam.c4gh", "rb") as f:
                _, edits = c4gh.read_header(f, c4gh.load_sk(f"{K}/{other}.sec"))
            feats[f"cb{k}_other_insider_skipped_bytes"].append(sum(edits[0::2]))
        feats["plain_insider_brca1_exon_ratio"].append(
            ratio(*sum_cov(bam, ins, f"{sd}/in.bed"), *sum_cov(bam, out, f"{sd}/out.bed")))
        v = decrypt(f"{sd}/cb10.bam.c4gh", f"{K}/breast_analyst.sec", f"{sd}/breast.bam")
        feats["cb10_breast_analyst_brca1_exon_ratio"].append(
            ratio(*sum_cov(v, ins, f"{sd}/in.bed"), *sum_cov(v, out, f"{sd}/out.bed")))
        for f in glob.glob(f"{sd}/*.c4gh") + glob.glob(f"{sd}/breast.bam*"):
            os.remove(f)
    R[tag] = {"samples": n, "with_deletion": sum(y), "seeds": list(range(100, 100 + n)), "depths": depths,
              "deletion": "chr17:43070000-43080000 het (BRCA1_del)", "insider_without_brca1": other,
              "scope": "background limited to the simulation windows of s0 (same for every sample)",
              "auroc": {k: auc(y, v) for k, v in feats.items()}, "values": feats, "labels": y}


# ---- P ----------------------------------------------------------------------------------
def part_p(W, R, teammate):
    sd = f"{W}/A"
    bam = f"{sd}/sample.bam"
    od = f"{W}/P"
    os.makedirs(od, exist_ok=True)
    head = f"{od}/head"
    if not os.path.exists(f"{head}/cryptbam"):
        os.makedirs(head, exist_ok=True)
        sh(f"git -C {os.path.dirname(ROOT)} archive HEAD cryptbam/cryptbam | tar -x -C {head} --strip-components=1")
    versions = [("committed (git HEAD)", head, "genomic"), ("merged", ROOT, "genomic"), ("merged", ROOT, "class")]
    if teammate:
        versions.insert(1, ("teammate", os.path.dirname(os.path.abspath(teammate)), "genomic"))
    pol = load_policy(POLICY)
    keys_for(pol, f"{W}/keys")
    json.dump(pol, open(f"{od}/policy.json", "w"))
    rows = []
    for label, path, layout in versions:
        out = f"{od}/{label.split()[0]}.{layout}"
        code = (f"import json; from cryptbam.pipeline import encrypt; "
                f"pol = json.load(open('{od}/policy.json')); "
                f"encrypt('{bam}', pol, '{out}', log=lambda *a: None" + (f", layout='{layout}')" if layout == "class" else ")"))
        r = subprocess.run(["/usr/bin/time", "-v", sys.executable, "-c", code], cwd=od, env={**os.environ, "PYTHONPATH": path},
                           capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stderr[-2000:])
        wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", r.stderr).group(1)
        rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", r.stderr).group(1))
        sec = sum(float(x) * 60 ** i for i, x in enumerate(reversed(wall.split(":"))))
        rows.append({"version": label, "layout": layout, "encrypt_s": round(sec, 1), "peak_rss_MB": round(rss / 1024, 1),
                     "reads_MB": round(os.path.getsize(out + ".bam.c4gh") / 2**20, 2),
                     "depth_MB": round(os.path.getsize(next(out + x for x in (".depth.c4gh", ".depth.bdg.c4gh")
                                                            if os.path.exists(out + x))) / 2**20, 2)})
    # same plaintext from every version (owner view, genomic layout)
    md5 = {}
    for label, path, layout in versions:
        if layout != "genomic":
            continue
        out = f"{od}/{label.split()[0]}.{layout}"
        with open(out + ".bam.c4gh", "rb") as f, open(f"{od}/owner.bam", "wb") as o:
            c4gh.decrypt(f, o, c4gh.load_sk(f"{W}/keys/owner.sec"))
        md5[label] = sh(f"md5sum < {od}/owner.bam").split()[0]
    # decryption: reading every segment (old reader) vs seeking past unreadable segments (merged reader)
    dec = {}
    import importlib.util
    spec = importlib.util.spec_from_file_location("c4gh_head", f"{head}/cryptbam/c4gh.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    for n in ("thal_analyst", "pediatric_cv_analyst", "owner"):
        for name, mod in (("full_scan (HEAD reader)", old), ("seek (merged reader)", c4gh)):
            t = time.time()
            with open(f"{od}/merged.class.bam.c4gh", "rb") as f, open(os.devnull, "wb") as o:
                st = mod.decrypt(f, o, mod.load_sk(f"{W}/keys/{n}.sec"))
            dec.setdefault(n, {})[name] = {"s": round(time.time() - t, 3), **st}
    for f in glob.glob(f"{od}/*.c4gh") + [f"{od}/owner.bam"]:
        if os.path.exists(f):
            os.remove(f)
    R["P"] = {"input": "simulated sample A", "encrypt": rows, "owner_plaintext_md5_genomic": md5, "decrypt": dec,
              "note": "each run once, /usr/bin/time -v (wall clock, max RSS)"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--parts", default="A,B1,B2,P")
    ap.add_argument("--samples", type=int, default=8)
    ap.add_argument("--teammate", default=None, help="teammate's cryptbam package directory")
    ap.add_argument("--json", default="sim_bench.json", help="result file inside WORK (one per parallel run)")
    a = ap.parse_args()
    W = os.path.abspath(a.work)
    os.makedirs(W, exist_ok=True)
    out = f"{W}/{a.json}"
    R = json.load(open(out)) if os.path.exists(out) else {}
    for p in a.parts.split(","):
        t = time.time()
        if p == "A":
            part_a(W, a.ref, R)
        elif p in ("B1", "B2"):
            part_b(W, a.ref, R, a.samples, p == "B2")
        elif p == "P":
            part_p(W, R, a.teammate)
        R.setdefault("_wall_s", {})[p] = round(time.time() - t, 1)
        json.dump(R, open(out, "w"), indent=1)
        print(p, "done", round(time.time() - t), "s", flush=True)
    shutil.rmtree(f"{W}/P/head", ignore_errors=True)


if __name__ == "__main__":
    main()
