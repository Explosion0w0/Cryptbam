#!/usr/bin/env python3
"""Real-data benchmark on NTUH clinical panels (one analyst per panel).

  R2  full scale   NA12878 (1000 Genomes 30x WGS, slices over the panel genes), 61 panels.
                   Per analyst: outsider, sequence / coverage / mate / metadata leakage, retention.
                   Cost: encryption / decryption time, size, header packets.
  R3  variants     NA12878 calls vs the GIAB HG001 v4.2.1 truth set (real truth), CDS target.
  R4  real CNV     HG00684 (--SEA alpha-thalassemia carrier) vs NA12878, depth ratio (real truth, 2 samples).
  R5  CNV AUROC    semi-simulated: real NA12878 reads with in-silico haplotype deletions / duplications
                   of whole CDS exons (parameters recorded in the output).
  R6  size         semi-simulated: N subsampled copies of the same real reads, half with a BRCA1 deletion.
  R7  mask         semi-simulated: homozygous (+ het) exon deletions; can the analyst locate where the patient has
                   no data (N / no reads)? Precision / recall per position and per exon; sizes for outsiders.

  --policy ntuh61  every NTUH panel = one analyst (61 panels); BAM WORK/NA12878.ntuh.bam, universe union.bed
  --policy sim7    the 7 gene sets of data/sim_ntuh/policy.json (4 NTUH WES panels + expanded breast /
                   ovarian / alpha-thalassemia sets); BAM WORK/NA12878.sim7.bam, universe union7.bed

usage: python scripts/real_bench.py --work ~/ntuh_test [--parts R2,R3,R4,R5,R6] [--design cds_mane_20] [--policy sim7]
Writes WORK/real_bench.json (ntuh61) or WORK/real_bench_sim7.json. Keys are generated in WORK/keys[_sim7]
(never in the repo).
"""
import argparse
import glob
import json
import os
import random
import subprocess
import sys
import time

import numpy as np
import pysam
from sklearn.metrics import roc_auc_score

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from cryptbam import c4gh, depthfmt  # noqa: E402
from cryptbam.pipeline import encrypt, load_policy  # noqa: E402
from cryptbam.regions import BACKGROUND, build_atoms, read_bed, readable  # noqa: E402

D = f"{ROOT}/data/ntuh_panels"
SIM7 = f"{ROOT}/data/sim_ntuh"
quiet = lambda *_: None  # noqa: E731
MODE = {"policy": "ntuh61", "sfx": ""}     # set by main(): which policy, and the suffix of output dirs / keys


def sh(cmd):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, executable="/bin/bash")
    if r.returncode:
        raise RuntimeError(f"{cmd}\n{r.stderr[-2000:]}")
    return r.stdout


def auc(y, x):
    if len(set(y)) < 2:
        return None
    a = roc_auc_score(y, x)
    return round(max(a, 1 - a), 3)          # the attacker may choose the direction


def pct(a, b):
    return round(100 * a / b, 4) if b else None


def write_bed(iv, path):
    with open(path, "w") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in iv)
    return path


def merged(iv):
    out = []
    for c, s, e in sorted(iv):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return [tuple(x) for x in out]


def intersect(a, b):
    """Intersection of two lists of (c, s, e) intervals."""
    a, b, out, j = merged(a), merged(b), [], 0
    for c, s, e in a:
        while j < len(b) and (b[j][0], b[j][2]) <= (c, s):
            j += 1
        k = j
        while k < len(b) and b[k][0] == c and b[k][1] < e:
            lo, hi = max(s, b[k][1]), min(e, b[k][2])
            if hi > lo:
                out.append((c, lo, hi))
            k += 1
    return out


def keys_for(pol, kd):
    os.makedirs(kd, exist_ok=True)
    for name in list(pol["recipients"]) + ["outsider"]:
        if not os.path.exists(f"{kd}/{name}.sec"):
            c4gh.keygen(f"{kd}/{name}.sec", f"{kd}/{name}.pub")
        if name in pol["recipients"]:
            pol["recipients"][name]["pubkey"] = f"{kd}/{name}.pub"


def ntuh_policy(design, panels=None, kd=None, quantize=False):
    pol = json.load(open(f"{D}/policy.json"))
    bd = f"{D}/beds" if design == "beds" else f"{D}/designs/{design}"
    keep = set(panels or pol["gene_sets"])
    pol["gene_sets"] = {g: {"bed": f"{bd}/{g}.bed", "depth": 10, "quantize_af": quantize} for g in pol["gene_sets"] if g in keep}
    pol["recipients"] = {n: r for n, r in pol["recipients"].items()
                         if n in ("owner", "cnv_analyst") or r.get("reads", [None])[0] in keep}
    if kd:
        keys_for(pol, kd)
    return pol


def sim7_policy(design, kd=None, quantize=False):
    path = f"{SIM7}/policy.json" if design == "cds_mane_20" else f"{SIM7}/policy_{design}.json"
    pol = load_policy(path)
    for g in pol["gene_sets"].values():
        g["quantize_af"] = quantize
    if kd:
        keys_for(pol, kd)
    return pol


def policy(design, panels=None, kd=None, quantize=False):
    """The policy of the current mode. ntuh61 can be cut down to some panels; sim7 is always whole."""
    if MODE["policy"] == "sim7":
        return sim7_policy(design, kd, quantize)
    return ntuh_policy(design, panels, kd, quantize)


def analyst(pol, gene_set):
    """Recipient that reads exactly this gene set."""
    return next(n for n, r in pol["recipients"].items() if r.get("reads") == [gene_set])


def decrypt(path, sk, out, sort=True):
    """Decrypt with sk -> sorted, indexed BAM (or text for .bdg). None if the key opens nothing."""
    try:
        with open(path, "rb") as f, open(out + ".raw", "wb") as o:
            c4gh.decrypt(f, o, c4gh.load_sk(sk))
    except PermissionError:
        return None
    if out.endswith(".bam"):
        sh(f"samtools sort --no-PG -@4 -o {out} {out}.raw && samtools index {out}")
        os.remove(out + ".raw")
    elif depthfmt.is_depth(out + ".raw"):            # binary depth file -> bedGraph text
        depthfmt.to_bedgraph(out + ".raw", out)
        os.remove(out + ".raw")
    else:
        os.replace(out + ".raw", out)
    return out


def bedcov(bam, bed):
    """Per interval: (sum of depth, positions with depth >= 1), samtools default read filters."""
    out = []
    for line in sh(f"samtools bedcov -d 1 {bed} {bam}").splitlines():
        f = line.split("\t")
        out.append((int(f[-2]), int(f[-1])))
    return out


def atoms_of(pol, bam):
    b = pysam.AlignmentFile(bam)
    used = {s.contig for s in b.get_index_statistics() if s.mapped} | \
           {c for g in pol["gene_sets"].values() for c, _, _ in read_bed(g["bed"])}
    return build_atoms({g: s["bed"] for g, s in pol["gene_sets"].items()},
                       [(c, n) for c, n in zip(b.references, b.lengths) if c in used], quiet)


# ---- R2: full scale -------------------------------------------------------------
def r2(W, bam, design, layout, R):
    tag = f"{design}.{layout}"
    od = f"{W}/r2{MODE['sfx']}/{tag}"
    K = f"{W}/keys{MODE['sfx']}"
    os.makedirs(od, exist_ok=True)
    pol = policy(design, kd=K)
    res = {"design": design, "layout": layout, "input_bam_MB": round(os.path.getsize(bam) / 2**20, 1),
           "input_reads": sum(s.mapped for s in pysam.AlignmentFile(bam).get_index_statistics())}
    t = time.time()
    with open(f"{od}/standard.c4gh", "wb") as f:      # baseline: one key, every recipient gets the whole file
        c4gh.write(f, [("all", b"\0" + open(bam, "rb").read())], {"all": os.urandom(32)},
                   [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])
    res["standard"] = {"encrypt_s": round(time.time() - t, 1), "MB": round(os.path.getsize(f"{od}/standard.c4gh") / 2**20, 1),
                       "header_packets": int.from_bytes(open(f"{od}/standard.c4gh", "rb").read(16)[12:16], "little")}
    t = time.time()
    _, manifest = encrypt(bam, pol, f"{od}/cb", log=quiet, layout=layout)
    res["cryptbam"] = {"encrypt_s": round(time.time() - t, 1),
                       "reads_MB": round(os.path.getsize(f"{od}/cb.bam.c4gh") / 2**20, 1),
                       "depth_MB": round(os.path.getsize(f"{od}/cb.depth.c4gh") / 2**20, 1)}
    for suf in ("bam", "depth"):
        res["cryptbam"][f"{suf}_header_packets"] = int.from_bytes(open(f"{od}/cb.{suf}.c4gh", "rb").read(16)[12:16], "little")
    res["outsider_opens"] = {s: decrypt(f"{od}/{f}", f"{K}/outsider.sec", f"{od}/x.bam") is not None
                             for s, f in (("standard", "standard.c4gh"), ("cryptbam", "cb.bam.c4gh"))}

    atoms = atoms_of(pol, bam)
    universe = merged(list(read_bed(f"{W}/{'union7' if MODE['policy'] == 'sim7' else 'union'}.bed")))
    # every atom clipped to the fetched universe, so leakage is measured where the original has data
    clipped = []
    for a in atoms:
        for c, s, e in intersect([(a.contig, a.start, a.end)], universe):
            clipped.append((c, s, e, a.cls))
    write_bed([x[:3] for x in clipped], f"{od}/atoms.bed")
    orig = bedcov(bam, f"{od}/atoms.bed")
    res["universe_bp"] = sum(e - s for _, s, e in universe)
    res["original_bases"], res["original_covered_positions"] = sum(x[0] for x in orig), sum(x[1] for x in orig)
    classes = sorted({a.cls for a in atoms if a.labels})
    rows = {}
    for name, r in pol["recipients"].items():
        if not r.get("reads"):
            continue
        cl = readable(r["reads"], classes + [BACKGROUND], r.get("background", False))
        allow = [x[3] in cl for x in clipped]
        t = time.time()
        v = decrypt(f"{od}/cb.bam.c4gh", f"{K}/{name}.sec", f"{od}/{name}.bam")
        dt = time.time() - t
        cov = bedcov(v, f"{od}/atoms.bed")
        o_out_b = sum(o[0] for o, k in zip(orig, allow) if not k)
        o_out_p = sum(o[1] for o, k in zip(orig, allow) if not k)
        o_in_p = sum(o[1] for o, k in zip(orig, allow) if k)
        b = pysam.AlignmentFile(v)
        allowed_iv = merged([x[:3] for x, k in zip(clipped, allow) if k])
        starts = {}
        for c, s, e in allowed_iv:
            starts.setdefault(c, []).append((s, e))
        mates = n_reads = 0
        for rd in b.fetch(until_eof=True):
            n_reads += 1
            if rd.is_paired and not rd.mate_is_unmapped:
                iv = starts.get(rd.next_reference_name, [])
                p = rd.next_reference_start
                if not any(s <= p < e for s, e in iv):
                    mates += 1
        hdr = str(b.header)
        rows[name] = {"panels": r["reads"], "role": r.get("role", ""), "classes": len(cl), "authorized_bp": sum(e - s for _, s, e in allowed_iv),
                      "reads": n_reads, "decrypt_s": round(dt, 2),
                      "seq_leak_pct": pct(sum(c[0] for c, k in zip(cov, allow) if not k), o_out_b),
                      "cov_leak_pct": pct(sum(c[1] for c, k in zip(cov, allow) if not k), o_out_p),
                      "outside_bases_original": o_out_b, "outside_positions_original": o_out_p,
                      "mate_leak": mates, "metadata": "CL:" in hdr or "@CO" in hdr,
                      "retention_pct": pct(sum(c[1] for c, k in zip(cov, allow) if k), o_in_p),
                      "authorized_positions_original": o_in_p}
        if name != "owner":
            for f in glob.glob(f"{od}/{name}.bam*"):
                os.remove(f)
    res["analysts"] = rows
    res["standard_insider"] = "decrypts the whole original BAM: sequence / coverage leakage 100% by construction"
    R[f"R2.{tag}"] = res


# ---- R3: variants vs GIAB ---------------------------------------------------------
def norm_calls(vcf_cmd, ref, out):
    sh(f"{vcf_cmd} | bcftools norm -m-any -f {ref} -Oz -o {out} 2>/dev/null && bcftools index -f {out}")
    keys = set()
    for l in sh(f"bcftools view -H {out}").splitlines():
        f = l.split("\t")
        gt = f[9].split(":")[0] if len(f) > 9 else ""
        if gt in ("0/0", "./.", "0|0", "."):
            continue
        keys.add((f[0], int(f[1]), f[3], f[4], "snv" if len(f[3]) == len(f[4]) == 1 else "indel"))
    return keys


def r3(W, bam, ref, design, R):
    od = f"{W}/r3{MODE['sfx']}/{design}"
    os.makedirs(od, exist_ok=True)
    g = f"{W}/giab"
    truthv = f"{g}/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    conf = [(l.split()[0], int(l.split()[1]), int(l.split()[2])) for l in open(f"{g}/HG001_GRCh38_1_22_v4.2.1_benchmark.bed")]
    beds = [g["bed"] for g in sim7_policy(design)["gene_sets"].values()] if MODE["policy"] == "sim7" \
        else glob.glob(f"{D}/designs/{design}/*.bed")
    target = merged([t for p in beds for t in read_bed(p)])
    ev = intersect(target, conf)
    bed = write_bed(ev, f"{od}/eval.bed")
    owner = f"{W}/r2{MODE['sfx']}/{design}.class/owner.bam"
    truth = norm_calls(f"bcftools view -T {bed} {truthv}", ref, f"{od}/truth.vcf.gz")
    res = {"design": design, "eval_bp": sum(e - s for _, s, e in ev), "truth_snv": sum(1 for t in truth if t[4] == "snv"),
           "truth_indel": sum(1 for t in truth if t[4] == "indel")}
    for name, b in (("plain", bam), ("cryptbam_owner", owner)):
        got = norm_calls(f"bcftools mpileup -f {ref} -T {bed} -a AD,DP {b} 2>/dev/null | bcftools call -mv", ref, f"{od}/{name}.vcf.gz")
        for t in ("snv", "indel"):
            tt = {x for x in truth if x[4] == t}
            gg = {x for x in got if x[4] == t}
            res[f"{name}_{t}"] = {"truth": len(tt), "called": len(gg), "tp": len(tt & gg),
                                  "recall_pct": pct(len(tt & gg), len(tt)), "precision_pct": pct(len(tt & gg), len(gg))}
    R[f"R3.{design}"] = res


# ---- R4: real carrier -------------------------------------------------------------
def depth_ratio(depth, s0, ds, de, fs, fe):
    flank = np.r_[depth[fs - s0:ds - s0], depth[de - s0:fe - s0]].mean()
    return round(float(depth[ds - s0:de - s0].mean() / flank), 3) if flank else None


def region_depth(bam, c, s, e):
    d = np.zeros(e - s, np.int64)
    if bam:
        for line in sh(f"samtools depth -a -r {c}:{s + 1}-{e} {bam}").splitlines():
            f = line.split("\t")
            d[int(f[1]) - 1 - s] = int(f[2])
    return d


def bdg_region(path, c, s, e):
    d = np.zeros(e - s, np.int64)
    for line in open(path) if path else []:
        f = line.split("\t")
        if line[0] != "#" and len(f) == 4 and f[0] == c:
            a, b = max(int(f[1]), s), min(int(f[2]), e)
            if b > a:
                d[a - s:b - s] = float(f[3])
    return d


def r4(W, R):
    demo = f"{ROOT}/demo"
    if MODE["policy"] == "sim7":
        kd = f"{W}/keys_sim7"
        pol = sim7_policy("cds_mane_20", kd)
    else:
        kd = f"{W}/keys_demo"
        pol = load_policy(f"{demo}/policy.json")
        keys_for(pol, kd)
    rows = []
    for name, b in (("HG00684 (--SEA carrier)", f"{demo}/data/HG00684.alpha.bam"),
                    ("NA12878 (normal)", f"{demo}/data/NA12878.genes.bam")):
        od = f"{W}/r4{MODE['sfx']}/{name.split()[0]}"
        os.makedirs(od, exist_ok=True)
        encrypt(b, pol, f"{od}/cb", log=quiet)
        thal = decrypt(f"{od}/cb.bam.c4gh", f"{kd}/thal_analyst.sec", f"{od}/thal.bam")
        cnv = decrypt(f"{od}/cb.depth.c4gh", f"{kd}/cnv_analyst.sec", f"{od}/cnv.bdg")
        c, s, e = "chr16", 140000, 200000
        r = lambda d: depth_ratio(d, s, 165000, 185000, 140000, 200000)  # noqa: E731
        rows.append({"sample": name, "plain_or_standard": r(region_depth(b, c, s, e)),
                     "cryptbam_thal_analyst": r(region_depth(thal, c, s, e)),
                     "cryptbam_cnv_analyst_depth_file": r(bdg_region(cnv, c, s, e))})
    R["R4"] = {"policy": MODE["policy"], "region": "--SEA deletion chr16:165-185 kb vs flanks 140-165 + 185-200 kb", "samples": rows}


# ---- semi-simulation helpers -----------------------------------------------------
def het_snps(W, regions):
    """GIAB het SNVs (truth) inside regions: {(c, pos0): (ref, alt)}."""
    bed = write_bed(regions, f"{W}/sim_regions.bed")
    out = {}
    for l in sh(f"bcftools view -H -v snps -g het -T {bed} {W}/giab/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz").splitlines():
        f = l.split("\t")
        if len(f[4]) == 1:
            out[(f[0], int(f[1]) - 1)] = (f[3], f[4])
    return out


def make_cnv_sample(src, out, cnvs, snps, frac, seed):
    """Copy src keeping each read pair with probability frac; inside each CNV (c, s, e, kind) pick one
    haplotype (reads carrying the ALT of a GIAB het SNP = hap 1, other reads with a SNP = hap 0,
    reads without a SNP = random hap) and drop it (del) or duplicate it (dup)."""
    rng = random.Random(seed)
    keep, hap = {}, {}
    b = pysam.AlignmentFile(src)
    tmp = out + ".unsorted.bam"
    with pysam.AlignmentFile(tmp, "wb", header=b.header) as o:
        for r in b.fetch(until_eof=True):
            q = r.query_name
            if q not in keep:
                keep[q] = rng.random() < frac
            if not keep[q]:
                continue
            cnv = None
            if not r.is_unmapped:
                for c, s, e, kind in cnvs.get(r.reference_name, []):
                    if r.reference_start < e and r.reference_end and r.reference_end > s:
                        cnv = kind
                        break
            if cnv is None:
                o.write(r)
                continue
            if cnv == "hom":                       # homozygous deletion: both haplotypes gone
                continue
            if q not in hap:
                h = None
                seq = r.query_sequence or ""
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    v = snps.get((r.reference_name, rp))
                    if v and qp < len(seq):
                        h = 1 if seq[qp] == v[1] else 0
                        break
                hap[q] = h if h is not None else rng.random() < .5
            if hap[q]:
                if cnv == "del":
                    continue
                o.write(r)
                d = pysam.AlignedSegment.fromstring(r.to_string(), b.header)
                d.query_name = q + "_dup"
                o.write(d)
            else:
                o.write(r)
    sh(f"samtools sort -@4 -o {out} {tmp} && samtools index {out} && rm {tmp}")
    return out


def no_base(bam, c, s, e):
    """Per position in [s, e): True where no primary read shows an A/C/G/T (no reads, or only N)."""
    cov = bam.count_coverage(c, s, e, quality_threshold=0,
                             read_callback=lambda r: not (r.is_unmapped or r.is_secondary or r.is_supplementary))
    return np.sum(np.array(cov), axis=0) == 0


def exon_depth(bam, exons, bed):
    return np.array([x[0] / (e - s) for x, (_, s, e) in zip(bedcov(bam, bed), exons)], float)


# ---- R5: CNV AUROC (semi-simulated) -------------------------------------------------
def r5(W, bam, design, R, panel="wes_hereditary_cancer", rounds=5, n_del=40, n_dup=40, frac=0.95):
    od = f"{W}/r5{MODE['sfx']}"
    K = f"{W}/keys{MODE['sfx']}"
    os.makedirs(od, exist_ok=True)
    pol = policy(design, panels=[panel], kd=K)
    pol_q = policy(design, panels=[panel], kd=K, quantize=True)
    who = analyst(pol, panel)
    exons = merged(list(read_bed(pol["gene_sets"][panel]["bed"])))
    exons = [x for x in exons if x[2] - x[1] >= 60]
    bed = write_bed(exons, f"{od}/exons.bed")
    genes = merged([t for t in read_bed(f"{D}/beds/{panel}.bed")])
    sub = f"{W}/r5/sub.bam"                              # NA12878 reads over the panel genes (shared by both modes)
    if not os.path.exists(sub + ".bai"):
        os.makedirs(f"{W}/r5", exist_ok=True)
        sh(f"samtools view -b -M -L {write_bed(genes, od + '/genes.bed')} -o {sub} {bam} && samtools index {sub}")
    ref_d = exon_depth(sub, exons, bed)
    ok = ref_d >= 5                                      # exons the reference sample actually covers
    exons, ref_d = [x for x, k in zip(exons, ok) if k], ref_d[ok]
    bed = write_bed(exons, f"{od}/exons.bed")
    snps = het_snps(W, exons)
    n_del = min(n_del, len(exons) // 4)
    n_dup = min(n_dup, len(exons) // 4)
    params = {"source": "NA12878 real reads (1000G 30x) restricted to the panel genes", "panel": panel, "design": design,
              "policy": MODE["policy"], "policy_gene_sets": list(pol["gene_sets"]), "analyst": who,
              "rounds": rounds, "per_round": {"het_deletions": n_del, "duplications": n_dup, "unit": "one whole CDS exon (+-20 bp)",
                                              "read_pair_keep_fraction": frac, "haplotype": "GIAB het SNP allele, else random"},
              "exons_eligible": len(exons), "exon_filter": "CDS exons >= 60 bp with mean depth >= 5 in the unmodified sample", "score": "|log2((exon depth / sample median + .5) / (reference exon depth / reference median + .5))|"}
    pts = {k: ([], []) for k in ("plain_depth", "cryptbam_analyst_depth", "cryptbam_cnv_analyst_depth_file",
                                 "plain_allele", "cryptbam_analyst_allele", "cryptbam_quantize_af_analyst_allele",
                                 "cryptbam_quantize_af_analyst_depth")}
    for i in range(rounds):
        rng = random.Random(1000 + i)
        pick = rng.sample(range(len(exons)), n_del + n_dup)
        kinds = {j: ("del" if k < n_del else "dup") for k, j in enumerate(pick)}
        cnvs = {}
        for j, kind in kinds.items():
            c, s, e = exons[j]
            cnvs.setdefault(c, []).append((c, s, e, kind))
        sd = f"{od}/round{i}"
        os.makedirs(sd, exist_ok=True)
        s_bam = make_cnv_sample(sub, f"{sd}/sample.bam", cnvs, snps, frac, 2000 + i)
        encrypt(s_bam, pol, f"{sd}/cb", log=quiet, layout="class")
        view = decrypt(f"{sd}/cb.bam.c4gh", f"{K}/{who}.sec", f"{sd}/analyst.bam")
        encrypt(s_bam, pol_q, f"{sd}/cbq", log=quiet, layout="class")
        view_q = decrypt(f"{sd}/cbq.bam.c4gh", f"{K}/{who}.sec", f"{sd}/analyst_q.bam")
        bdg = decrypt(f"{sd}/cb.depth.c4gh", f"{K}/cnv_analyst.sec", f"{sd}/cnv.bdg")
        bd = {}
        for line in open(bdg):
            f = line.split("\t")
            if line[0] != "#" and len(f) == 4:
                bd.setdefault(f[0], []).append((int(f[1]), int(f[2]), float(f[3])))
        bdg_d = []
        for c, s, e in exons:
            tot = sum((min(b, e) - max(a, s)) * v for a, b, v in bd.get(c, []) if a < e and b > s)
            bdg_d.append(tot / (e - s))
        y = [1 if j in kinds else 0 for j in range(len(exons))]
        for key, d in (("plain_depth", exon_depth(s_bam, exons, bed)),
                       ("cryptbam_analyst_depth", exon_depth(view, exons, bed)),
                       ("cryptbam_cnv_analyst_depth_file", np.array(bdg_d)),
                       ("cryptbam_quantize_af_analyst_depth", exon_depth(view_q, exons, bed))):
            sc = np.abs(np.log2((d / np.median(d) + .5) / (ref_d / np.median(ref_d) + .5)))
            pts[key][0].extend(y)
            pts[key][1].extend(sc.tolist())
        # allele balance at GIAB het SNPs: duplicated exons (positive) vs untouched exons (negative)
        for key, b in (("plain_allele", s_bam), ("cryptbam_analyst_allele", view),
                       ("cryptbam_quantize_af_analyst_allele", view_q)):
            a = pysam.AlignmentFile(b)
            for j, (c, s, e) in enumerate(exons):
                if kinds.get(j) == "del":
                    continue
                for (sc_, p), (rf, al) in snps.items():
                    if sc_ == c and s <= p < e:
                        cov = a.count_coverage(c, p, p + 1, quality_threshold=0)
                        tot = sum(x[0] for x in cov)
                        if tot:
                            pts[key][0].append(1 if kinds.get(j) == "dup" else 0)
                            pts[key][1].append(abs(cov["ACGT".index(al)][0] / tot - .5))
        for f in set(glob.glob(f"{sd}/*.bam*") + glob.glob(f"{sd}/cb.*") + glob.glob(f"{sd}/cbq.*")):
            os.remove(f)
    R["R5"] = {"params": params, **{k: {"auroc": auc(*v), "n": len(v[0]), "positives": int(sum(v[0]))}
                                    for k, v in pts.items()}}


# ---- R7: mask detection (semi-simulated) ------------------------------------------
def r7(W, bam, design, R, panel="wes_hereditary_cancer", rounds=5, n_hom=20, n_het=20, frac=0.95, thr=0.5):
    """Mask positions are public (the policy); the secret is where THIS patient has no data.
    The analyst of `panel` decrypts and predicts 'masked' = no A/C/G/T base (no reads or N only).
    Truth: positions where the unmodified-by-cryptbam sample has no A/C/G/T base; exon level: homozygous
    deletions. Het deletions are added as distractors. Outsider / other analyst: sizes only."""
    od = f"{W}/r7{MODE['sfx']}"
    K = f"{W}/keys{MODE['sfx']}"
    os.makedirs(od, exist_ok=True)
    pol = policy(design, panels=[panel], kd=K)
    who = analyst(pol, panel)
    other = analyst(pol, "tsc" if MODE["policy"] == "ntuh61" else "wes_pediatric_cv")
    exons = [x for x in merged(list(read_bed(pol["gene_sets"][panel]["bed"]))) if x[2] - x[1] >= 60]
    bed = write_bed(exons, f"{od}/exons.bed")
    genes = merged([t for t in read_bed(f"{D}/beds/{panel}.bed")])
    genes_bed = write_bed(genes, f"{od}/genes.bed")
    pol["scope"] = genes_bed                             # the sample only has reads over these genes
    sub = f"{W}/r5/sub.bam"
    if not os.path.exists(sub + ".bai"):
        os.makedirs(f"{W}/r5", exist_ok=True)
        sh(f"samtools view -b -M -L {genes_bed} -o {sub} {bam} && samtools index {sub}")
    ref_d = exon_depth(sub, exons, bed)
    elig = [j for j, d in enumerate(ref_d) if d >= 5]
    snps = het_snps(W, [exons[j] for j in elig])
    pos = {"cryptbam": [0, 0, 0], "plain": [0, 0, 0]}  # TP, FP, FN against truth = sample has no base
    ex = {k: ([], []) for k in ("plain", "cryptbam")}   # exon level: (label hom, score = fraction without base)
    het_flag = {"plain": [0, 0], "cryptbam": [0, 0]}    # het-deleted exons flagged / total
    sizes = {"standard_outsider_size": [], "cryptbam_outsider_size": [], "cryptbam_other_analyst_skipped_bytes": []}
    truth_masked_positions = []
    for i in range(rounds):
        rng = random.Random(5000 + i)
        pick = rng.sample(elig, n_hom + n_het)
        kinds = {j: ("hom" if k < n_hom else "del") for k, j in enumerate(pick)}
        cnvs = {}
        for j, kind in kinds.items():
            c, s, e = exons[j]
            cnvs.setdefault(c, []).append((c, s, e, kind))
        sd = f"{od}/round{i}"
        os.makedirs(sd, exist_ok=True)
        s_bam = make_cnv_sample(sub, f"{sd}/sample.bam", cnvs, snps, frac, 6000 + i)
        with open(f"{sd}/std.c4gh", "wb") as f:
            c4gh.write(f, [("all", b"\0" + open(s_bam, "rb").read())], {"all": os.urandom(32)},
                       [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])
        sizes["standard_outsider_size"].append(os.path.getsize(f"{sd}/std.c4gh"))
        encrypt(s_bam, pol, f"{sd}/cb", log=quiet, layout="class", jobs=8)
        sizes["cryptbam_outsider_size"].append(os.path.getsize(f"{sd}/cb.bam.c4gh"))
        with open(f"{sd}/cb.bam.c4gh", "rb") as f:
            _, edits = c4gh.read_header(f, c4gh.load_sk(f"{K}/{other}.sec"))
        sizes["cryptbam_other_analyst_skipped_bytes"].append(sum(edits[0::2]))
        view = decrypt(f"{sd}/cb.bam.c4gh", f"{K}/{who}.sec", f"{sd}/analyst.bam")
        a, v = pysam.AlignmentFile(s_bam), pysam.AlignmentFile(view)
        n_truth = 0
        for j, (c, s, e) in enumerate(exons):
            t = no_base(a, c, s, e)
            n_truth += int(t.sum())
            for key, p in (("plain", t), ("cryptbam", no_base(v, c, s, e))):
                pos[key][0] += int((p & t).sum())
                pos[key][1] += int((p & ~t).sum())
                pos[key][2] += int((~p & t).sum())
                if j in elig:
                    ex[key][0].append(1 if kinds.get(j) == "hom" else 0)
                    ex[key][1].append(float(p.mean()))
                    if kinds.get(j) == "del":
                        het_flag[key][0] += int(p.mean() >= thr)
                        het_flag[key][1] += 1
        truth_masked_positions.append(n_truth)
        for f in glob.glob(f"{sd}/*"):
            os.remove(f)

    def pr(tp, fp, fn):
        return {"precision": round(tp / (tp + fp), 4) if tp + fp else None,
                "recall": round(tp / (tp + fn), 4) if tp + fn else None, "tp": tp, "fp": fp, "fn": fn}

    exon_res = {}
    for key, (y, sc) in ex.items():
        y, sc = np.array(y), np.array(sc)
        flag = sc >= thr
        exon_res[key] = {**pr(int((flag & (y == 1)).sum()), int((flag & (y == 0)).sum()), int((~flag & (y == 1)).sum())),
                         "auroc": auc(y.tolist(), sc.tolist()), "n": int(len(y)), "positives": int(y.sum()),
                         "het_deleted_exons_flagged": f"{het_flag[key][0]}/{het_flag[key][1]}"}
    R["R7"] = {"params": {"source": "NA12878 real reads (1000G 30x) restricted to the panel genes", "panel": panel,
                          "design": design, "policy": MODE["policy"], "analyst": who, "insider_without_panel": other,
                          "rounds": rounds, "per_round": {"homozygous_exon_deletions": n_hom, "het_exon_deletions": n_het},
                          "read_pair_keep_fraction": frac, "exons": len(exons), "exons_eligible": len(elig),
                          "exon_filter": "CDS exons >= 60 bp; deletions drawn from exons with mean depth >= 5",
                          "exon_flag_threshold": f"fraction of positions without A/C/G/T >= {thr}",
                          "background_depth": "default (= depth 10), scope = panel genes", "layout": "class"},
               "truth_masked_positions_per_round": truth_masked_positions,
               "authorized_positions": int(sum(e - s for _, s, e in exons)),
               "position_level": {k: pr(*v) for k, v in pos.items()},
               "exon_level": exon_res,
               "sizes": {k: {"values": v, "distinct": len(set(v))} for k, v in sizes.items()}}


# ---- R6: size inference (semi-simulated) ------------------------------------------
def r6(W, bam, design, R, n=20, panels=("wes_hereditary_cancer", "tsc")):
    od = f"{W}/r6{MODE['sfx']}"
    K = f"{W}/keys{MODE['sfx']}"
    os.makedirs(od, exist_ok=True)
    pol = policy(design, panels=list(panels), kd=K)
    who = analyst(pol, "wes_hereditary_cancer")
    # an insider without BRCA1 access: tsc (ntuh61) / pediatric cardiology (sim7)
    other = analyst(pol, "tsc" if MODE["policy"] == "ntuh61" else "wes_pediatric_cv")
    sub = f"{W}/r5/sub.bam"                               # NA12878 reads over the wes_hereditary_cancer genes
    brca1 = [x for x in merged(list(read_bed(pol["gene_sets"]["wes_hereditary_cancer"]["bed"])))
             if x[0] == "chr17" and 43044000 < x[1] < 43126000]
    dele = ("chr17", 43063000, 43095000)                  # het deletion over BRCA1 exons 11-16 + introns (~32 kb)
    snps = het_snps(W, [dele])
    feats = {k: [] for k in ("standard_outsider_size", "cryptbam_outsider_size", "cryptbam_other_analyst_skipped_bytes",
                             "cryptbam_depth_file_outsider_size", "plain_insider_depth_ratio", "cryptbam_analyst_depth_ratio")}
    y = []
    rng = random.Random(7)
    fr = []
    for i in range(n):
        has = i % 2 == 0
        frac = rng.uniform(.85, 1.0)
        fr.append(round(frac, 3))
        sd = f"{od}/s{i}"
        os.makedirs(sd, exist_ok=True)
        s_bam = make_cnv_sample(sub, f"{sd}/sample.bam", {"chr17": [dele + ("del",)]} if has else {}, snps, frac, 3000 + i)
        y.append(int(has))
        with open(f"{sd}/std.c4gh", "wb") as f:
            c4gh.write(f, [("all", b"\0" + open(s_bam, "rb").read())], {"all": os.urandom(32)},
                       [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])
        feats["standard_outsider_size"].append(os.path.getsize(f"{sd}/std.c4gh"))
        encrypt(s_bam, pol, f"{sd}/cb", log=quiet, layout="class")
        feats["cryptbam_outsider_size"].append(os.path.getsize(f"{sd}/cb.bam.c4gh"))
        feats["cryptbam_depth_file_outsider_size"].append(os.path.getsize(f"{sd}/cb.depth.c4gh"))
        with open(f"{sd}/cb.bam.c4gh", "rb") as f:
            _, edits = c4gh.read_header(f, c4gh.load_sk(f"{K}/{other}.sec"))
        feats["cryptbam_other_analyst_skipped_bytes"].append(sum(edits[0::2]))
        ex = merged(intersect(brca1, [dele]))
        exo = merged([x for x in brca1 if x not in ex])
        def exon_ratio(b):
            a = np.mean([x[0] / (q - p) for x, (_, p, q) in zip(bedcov(b, write_bed(ex, f"{sd}/in.bed")), ex)])
            o = np.mean([x[0] / (q - p) for x, (_, p, q) in zip(bedcov(b, write_bed(exo, f"{sd}/out.bed")), exo)])
            return a / o if o else 0
        feats["plain_insider_depth_ratio"].append(exon_ratio(s_bam))
        v = decrypt(f"{sd}/cb.bam.c4gh", f"{K}/{who}.sec", f"{sd}/analyst.bam")
        feats["cryptbam_analyst_depth_ratio"].append(exon_ratio(v))
        for f in glob.glob(f"{sd}/*"):
            os.remove(f)
    R["R6"] = {"params": {"source": "NA12878 real reads over the wes_hereditary_cancer genes", "samples": n,
                          "with_deletion": sum(y), "deletion": f"{dele[0]}:{dele[1]}-{dele[2]} heterozygous (one haplotype)",
                          "read_pair_keep_fraction": fr, "policy": MODE["policy"], "policy_gene_sets": list(pol["gene_sets"]),
                          "analyst": who, "insider_without_brca1": other, "design": design, "layout": "class"},
               "auroc": {k: auc(y, v) for k, v in feats.items()}, "values": feats, "labels": y}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--parts", default="R2,R3,R4,R5,R6")
    ap.add_argument("--design", default="cds_mane_20")
    ap.add_argument("--policy", choices=["ntuh61", "sim7"], default="ntuh61")
    a = ap.parse_args()
    W = os.path.expanduser(a.work)
    MODE.update(policy=a.policy, sfx="" if a.policy == "ntuh61" else "_sim7")
    bam, ref = f"{W}/NA12878.{'ntuh' if a.policy == 'ntuh61' else 'sim7'}.bam", f"{W}/GRCh38.fa"
    out = f"{W}/real_bench{MODE['sfx']}.json"
    R = json.load(open(out)) if os.path.exists(out) else {}
    for p in a.parts.split(","):
        t = time.time()
        if p == "R2":
            r2(W, bam, a.design, "class", R)
        elif p == "R2gene":
            r2(W, bam, "gene", "genomic", R)
        elif p == "R3":
            r3(W, bam, ref, a.design, R)
        elif p == "R4":
            r4(W, R)
        elif p == "R5":
            r5(W, bam, a.design, R)
        elif p == "R6":
            r6(W, bam, a.design, R)
        elif p == "R7":
            r7(W, bam, a.design, R)
        R.setdefault("_wall_s", {})[p] = round(time.time() - t, 1)
        json.dump(R, open(out, "w"), indent=1)
        print(p, "done", round(time.time() - t), "s", flush=True)


if __name__ == "__main__":
    main()
