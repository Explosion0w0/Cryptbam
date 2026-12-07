#!/usr/bin/env python3
"""Simulate a 30x paired-end sample over the gene sets of a cryptbam policy, with known variants
and CNVs, so that leakage and utility can be measured exactly.

Coverage model ("exome-like"): reads come only from simulation windows =
  every target interval of every gene set in the policy +/- FLANK bp (merged), plus
  EXTRA_WINDOWS (three contiguous 120-200 kb windows around BRCA2, the alpha-globin locus and BRCA1,
  as in the earlier simulation, so whole-gene CNVs and a background CNV can be tested).
Inside the windows the depth is uniform (no capture bias). Sequence = real GRCh38 (--ref), so
repeats and homopolymers are real; reads are placed at their true position (perfect aligner),
MAPQ 60. Contigs keep their GRCh38 names and lengths.

Per haplotype (diploid everywhere, also chrX):
  SNP     one every SNP_EVERY +/- 200 bp of window; genotype 1|0 : 0|1 : 1|1 = .35 : .35 : .30
  indel   one every INDEL_EVERY +/- 1000 bp; 50% deletion / 50% insertion; length 1 + Geometric(.45)
          capped at 15; same genotype mix; never within 30 bp of another variant, in a CNV +/- 100 bp,
          or over an N
  CNV     CNVS below: whole-region (BRCA1, BRCA2, --SEA, background) and exon-level CNVs, one in a
          gene that only one analyst's gene set contains. het_del = copies (1, 0), dup = (2, 1)
          (tandem copy, inside each window it touches)
Reads: fragment length N(350, 35) clipped to [read_len + 20, 600], read 150 bp; base error 0.2%
(quality 8-20, else 28-40); 2% of fragments duplicated (flag 0x400); first/second in pair random.
Header keeps a fake @PG CL path and an @CO patient note (metadata-leak test).

Writes OUTDIR/sample.bam(+.bai), truth_variants.tsv, truth.vcf.gz(+.tbi), truth_cnv.bed, windows.bed,
sim_params.json.

usage: python scripts/simulate_panels.py --ref GRCh38.fa --outdir DIR [--seed 7] [--skip-cnv NAME ...]
       [--depth 30] [--policy data/sim_ntuh/policy.json]
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np
import pysam

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from cryptbam.pipeline import load_policy  # noqa: E402
from cryptbam.regions import read_bed  # noqa: E402

PRIMARY = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
FLANK = 500
SNP_EVERY, INDEL_EVERY = 700, 4000
EXTRA_WINDOWS = [("chr13", 32_300_000, 32_420_000), ("chr16", 100_000, 240_000), ("chr17", 43_000_000, 43_200_000)]
COPIES = {"het_del": (1, 0), "dup": (2, 1)}
# name, kind, then either (contig, start, end) or ("exons", gene set, gene, first, last) = CDS targets
# first..last (1-based, genomic order) of that gene in the gene set's BED, +/- 250 bp
CNVS = [
    ("BRCA1_del", "het_del", "chr17", 43_070_000, 43_080_000),     # breast + ovarian + hereditary cancer + ACMG
    ("BRCA2_dup", "dup", "chr13", 32_350_000, 32_360_000),         # same four gene sets
    ("SEA_del", "het_del", "chr16", 165_000, 185_000),             # --SEA alpha-thalassemia (a-thalassemia)
    ("background_del", "het_del", "chr17", 43_150_000, 43_160_000),  # outside every gene set (owner only)
    ("ACTN2_del", "het_del", "exons", "wes_pediatric_cv", "ACTN2", 3, 7),
    ("PKD2_dup", "dup", "exons", "wes_hypokalemia_renal_disease", "PKD2", 3, 7),
    ("BAP1_del", "het_del", "exons", "wes_hereditary_cancer", "BAP1", 4, 8),
    ("OTC_del", "het_del", "exons", "wes_acmg_sf_v3_2", "OTC", 2, 5),
    ("RAD51_dup", "dup", "exons", "breast_cancer", "RAD51", 3, 6),
    ("CTNNB1_del", "het_del", "exons", "ovarian_cancer", "CTNNB1", 4, 8),
    ("ATRX_dup", "dup", "exons", "a-thalassemia", "ATRX", 10, 15),
]
CODE = np.full(256, 4, np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
BASES = np.frombuffer(b"ACGTN", np.uint8)


def merged(iv):
    out = []
    for c, s, e in sorted(iv):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return [tuple(x) for x in out]


def resolve_cnvs(pol, skip):
    out = []
    for name, kind, *loc in CNVS:
        if name in skip:
            continue
        if loc[0] == "exons":
            _, gs, gene, first, last = loc
            ex = sorted((c, s, e) for c, s, e, g in
                        ((l.split()[0], int(l.split()[1]), int(l.split()[2]), l.split()[3])
                         for l in open(pol["gene_sets"][gs]["bed"]) if l.strip()) if g == gene)
            c, s, e = ex[first - 1][0], ex[first - 1][1] - 250, ex[last - 1][2] + 250
            out.append((name, kind, c, s, e, f"{gene} CDS targets {first}-{last} ({gs})"))
        else:
            out.append((name, kind, *loc, ""))
    return out


def align(rmap):
    """CIGAR for a read from its reference map (-1 = inserted base): the longest collinear block
    is aligned, the rest soft-clipped, like a local aligner. None if < 30 aligned bases."""
    blocks, cur, prev = [], [], None
    for i, r in enumerate(rmap):
        if r >= 0 and prev is not None and not (prev < r <= prev + 51):
            blocks.append(cur)
            cur = []
        cur.append(i)
        if r >= 0:
            prev = r
    blocks.append(cur)
    best = max(blocks, key=lambda b: sum(1 for i in b if rmap[i] >= 0))
    while best and rmap[best[0]] < 0:
        best = best[1:]
    while best and rmap[best[-1]] < 0:
        best = best[:-1]
    if sum(1 for i in best if rmap[i] >= 0) < 30:
        return None
    s, e = best[0], best[-1] + 1
    cig = []

    def push(op, n):
        if cig and cig[-1][0] == op:
            cig[-1][1] += n
        else:
            cig.append([op, n])
    if s:
        push("S", s)
    prev = None
    for i in range(s, e):
        r = rmap[i]
        if r < 0:
            push("I", 1)
        else:
            if prev is not None and r > prev + 1:
                push("D", r - prev - 1)
            push("M", 1)
            prev = r
    if e < len(rmap):
        push("S", len(rmap) - e)
    return int(rmap[s]), cig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True, help="GRCh38 FASTA (+.fai) with chr names")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--policy", default=f"{ROOT}/data/sim_ntuh/policy.json")
    ap.add_argument("--depth", type=float, default=30)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--skip-cnv", action="append", default=[], help="CNV name to leave out (repeatable)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    L, rng = a.read_len, np.random.default_rng(a.seed)
    os.makedirs(a.outdir, exist_ok=True)
    pol = load_policy(a.policy)
    fa = pysam.FastaFile(a.ref)
    lens = dict(zip(fa.references, fa.lengths))
    targets = [(c, s, e) for g in pol["gene_sets"].values() for c, s, e in read_bed(g["bed"]) if c in PRIMARY]
    windows = merged([(c, max(0, s - FLANK), min(lens[c], e + FLANK)) for c, s, e in targets] + EXTRA_WINDOWS)
    cnvs = resolve_cnvs(pol, set(a.skip_cnv))

    # ---- variants (kept per window) --------------------------------------------------
    win_snps = [[] for _ in windows]           # (pos, alt code, gt)
    win_indels = [[] for _ in windows]         # (pos, deleted length, inserted bases, gt)
    truth, gts = [], [(1, 0), (0, 1), (1, 1)]
    for wi, (c, ws, we) in enumerate(windows):
        ref = fa.fetch(c, ws, we).upper()
        taken = []

        def free(p):
            return all(abs(p - q) > 30 for q in taken[-3:]) and \
                not any(cc == c and s - 100 <= p < e + 100 for _, _, cc, s, e, _ in cnvs)
        p = ws + 300 + int(rng.integers(0, INDEL_EVERY))
        while p < we - 300:
            ln = min(int(rng.geometric(.45)), 15)
            gt = gts[rng.choice(3, p=[.35, .35, .3])]
            if rng.random() < .5:                              # delete ln bases after the anchor base
                seg = ref[p - ws - 1:p - ws + ln]
                if "N" not in seg and free(p):
                    win_indels[wi].append((p, ln, "", gt))
                    truth.append((c, p - 1, seg, seg[0], f"{gt[0]}|{gt[1]}", "INDEL"))
                    taken.append(p)
            else:                                              # insert ln bases before p
                ins = "".join(rng.choice(list("ACGT"), ln))
                anc = ref[p - ws - 1]
                if anc != "N" and free(p):
                    win_indels[wi].append((p, 0, ins, gt))
                    truth.append((c, p - 1, anc, anc + ins, f"{gt[0]}|{gt[1]}", "INDEL"))
                    taken.append(p)
            p += INDEL_EVERY + int(rng.integers(-1000, 1000))
        for p in range(ws + 150, we - 150, SNP_EVERY):
            p += int(rng.integers(-200, 200))
            if not ws <= p < we or ref[p - ws] == "N" or any(abs(p - q) <= 30 for q in taken):
                continue
            rb = ref[p - ws]
            alt = str(rng.choice([b for b in "ACGT" if b != rb]))
            gt = gts[rng.choice(3, p=[.35, .35, .3])]
            win_snps[wi].append((p, int(CODE[ord(alt)]), gt))
            truth.append((c, p, rb, alt, f"{gt[0]}|{gt[1]}", "SNP"))

    # ---- reads -------------------------------------------------------------------------
    contigs = [c for c in PRIMARY if c in lens]
    sq = "".join(f"@SQ\tSN:{c}\tLN:{lens[c]}\n" for c in contigs)
    header = ("@HD\tVN:1.6\tSO:unsorted\n" + sq + "@RG\tID:S1\tSM:SIM_PATIENT_001\tPL:ILLUMINA\n"
              "@PG\tID:bwa\tPN:bwa\tCL:bwa mem -R @RG\\tID:S1 /secret/path/patient001.fq\n"
              "@CO\tpatient=SIM_PATIENT_001 referral=pediatric-cardiology+renal+hereditary-cancer\n")
    out = os.path.join(a.outdir, "sample.bam")
    sorter = subprocess.Popen(f"samtools sort -@{a.threads} -m 768M -o {out} -", shell=True,
                              stdin=subprocess.PIPE, executable="/bin/bash")
    w = sorter.stdin
    w.write(header.encode())
    n_pairs = n_dup = n_split = 0
    for wi, (c, ws, we) in enumerate(windows):
        ref = CODE[np.frombuffer(fa.fetch(c, ws, we).upper().encode(), np.uint8)]
        cnv_here = [(max(s, ws), min(e, we), COPIES[k]) for _, k, cc, s, e, _ in cnvs if cc == c and s < we and e > ws]
        for h in (0, 1):
            # haplotype = pieces of the reference (with this haplotype's SNP alleles), indels, CNV copies
            hr = ref.copy()
            for p, alt, gt in win_snps[wi]:
                if gt[h]:
                    hr[p - ws] = alt
            ev = [(p, 0, rl, ins) for p, rl, ins, gt in win_indels[wi] if gt[h]] + \
                 [(s, 1, e, cp[h]) for s, e, cp in cnv_here if cp[h] != 1]
            seq_parts, map_parts, cur = [], [], ws
            for p, typ, x, y in sorted(ev):
                if p < cur:
                    continue
                seq_parts.append(hr[cur - ws:p - ws])
                map_parts.append(np.arange(cur, p))
                if typ == 0:                       # indel: insertion y before p, or delete x bases
                    if y:
                        seq_parts.append(CODE[np.frombuffer(y.encode(), np.uint8)])
                        map_parts.append(np.full(len(y), -1))
                    cur = p + x
                else:                              # CNV piece [p, x): y = 0 copies or 2 (tandem)
                    for _ in range(y):
                        seq_parts.append(hr[p - ws:x - ws])
                        map_parts.append(np.arange(p, x))
                    cur = x
            seq_parts.append(hr[cur - ws:])
            map_parts.append(np.arange(cur, we))
            hseq, hmap = np.concatenate(seq_parts), np.concatenate(map_parts).astype(np.int64)
            n = len(hseq)
            nfrag = int(round(a.depth / 2 * n / (2 * L)))
            if n < 2 * L + 100 or nfrag == 0:
                continue
            fl = np.clip(rng.normal(350, 35, nfrag), L + 20, min(600, n - 1)).astype(np.int64)
            st = (rng.random(nfrag) * (n - fl)).astype(np.int64)
            first = rng.random(nfrag) < .5
            dup = rng.random(nfrag) < .02
            idx = np.stack([st, st + fl - L], 1)[:, :, None] + np.arange(L)   # read 1 forward, read 2 reverse
            true_b = hseq[idx]
            err = (rng.random(true_b.shape) < .002) & (true_b < 4)
            q = np.where(err, (true_b + rng.integers(1, 4, true_b.shape)) % 4, true_b).astype(np.uint8)
            qual = rng.integers(28, 41, q.shape).astype(np.uint8)
            qual[err] = rng.integers(8, 21, int(err.sum())).astype(np.uint8)
            rm = hmap[idx]
            contig = (rm >= 0).all(2) & (np.diff(rm, axis=2) == 1).all(2)
            ref_at = np.where(rm >= 0, ref[np.clip(rm - ws, 0, len(ref) - 1)], 255)
            mism = (q != ref_at).sum(2)
            seqs, quals = BASES[q], qual + 33
            for f in range(nfrag):
                n_pairs += 1
                al = []
                for side in (0, 1):
                    if contig[f, side]:
                        p0 = int(rm[f, side, 0])
                        al.append((p0, f"{L}M", int(mism[f, side]), p0 + L))
                        continue
                    n_split += 1
                    x = align(rm[f, side].tolist())
                    if x is None:
                        al.append(None)
                        continue
                    pos, cig = x
                    nm, qp, rp = 0, 0, pos
                    for op, ln in cig:
                        if op == "M":
                            nm += int((q[f, side, qp:qp + ln] != ref[rp - ws:rp - ws + ln]).sum())
                            qp, rp = qp + ln, rp + ln
                        elif op == "I":
                            nm, qp = nm + ln, qp + ln
                        elif op == "D":
                            nm, rp = nm + ln, rp + ln
                        else:
                            qp += ln
                    al.append((pos, "".join(f"{ln}{op}" for op, ln in cig), nm, rp))
                if al[0] is None and al[1] is None:
                    continue
                for side in (0, 1):                # unmapped read: placed at its mate
                    if al[side] is None:
                        o = al[1 - side]
                        al[side] = (o[0], "*", None, o[0])
                both = al[0][1] != "*" and al[1][1] != "*"
                span = max(al[0][3], al[1][3]) - min(al[0][0], al[1][0])
                name = f"SIM:{c}:{n_pairs}"
                lines = []
                for copy in range(2 if dup[f] else 1):
                    for side in (0, 1):
                        p0, cg, nm, _ = al[side]
                        o = al[1 - side]
                        flag = 0x1 | (0x40 if (side == 0) == first[f] else 0x80) | (0x10 if side else 0x20) | \
                            (0x400 if copy else 0) | (0x4 if cg == "*" else 0) | (0x8 if o[1] == "*" else 0) | \
                            (0x2 if both else 0)
                        tlen = (span if (p0, side) < (o[0], 1 - side) else -span) if both else 0
                        tags = ("" if nm is None else f"\tNM:i:{nm}") + "\tRG:Z:S1" + (f"\tMC:Z:{o[1]}" if both else "")
                        lines.append(f"{name}{':dup' if copy else ''}\t{flag}\t{c}\t{p0 + 1}\t{0 if cg == '*' else 60}\t"
                                     f"{cg}\t=\t{o[0] + 1}\t{tlen}\t{seqs[f, side].tobytes().decode()}\t"
                                     f"{quals[f, side].tobytes().decode()}{tags}\n")
                    n_dup += copy
                w.write("".join(lines).encode())
    w.close()
    if sorter.wait():
        raise SystemExit("samtools sort failed")
    pysam.index(out)

    # ---- truth -----------------------------------------------------------------------
    truth.sort(key=lambda t: (contigs.index(t[0]), t[1]))
    with open(os.path.join(a.outdir, "truth_variants.tsv"), "w") as f:
        f.write("#contig\tpos0\tref\talt\tgt\ttype\n")
        f.writelines("\t".join(map(str, t)) + "\n" for t in truth)
    vcf = os.path.join(a.outdir, "truth.vcf")
    with open(vcf, "w") as f:
        f.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length={lens[c]}>\n" for c in contigs) +
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSIM\n")
        f.writelines(f"{c}\t{p + 1}\t.\t{r}\t{al}\t.\tPASS\t.\tGT\t{gt}\n" for c, p, r, al, gt, _ in truth)
    pysam.tabix_index(vcf, preset="vcf", force=True)
    with open(os.path.join(a.outdir, "truth_cnv.bed"), "w") as f:
        f.writelines(f"{c}\t{s}\t{e}\t{k}\tCN={sum(COPIES[k])}\t{n}\t{d}\n" for n, k, c, s, e, d in cnvs)
    with open(os.path.join(a.outdir, "windows.bed"), "w") as f:
        f.writelines(f"{c}\t{s}\t{e}\n" for c, s, e in windows)
    params = {"seed": a.seed, "depth": a.depth, "read_len": L, "fragment": "N(350, 35) clipped to [read_len+20, 600]",
              "base_error": 0.002, "duplicate_fraction": 0.02, "flank": FLANK, "snp_every": SNP_EVERY,
              "indel_every": INDEL_EVERY, "policy": os.path.relpath(a.policy, ROOT), "reference": a.ref,
              "windows": len(windows), "window_bp": sum(e - s for _, s, e in windows),
              "snps": sum(1 for t in truth if t[5] == "SNP"), "indels": sum(1 for t in truth if t[5] == "INDEL"),
              "cnvs": [dict(zip(("name", "kind", "contig", "start", "end", "detail"), x)) for x in cnvs],
              "fragments": n_pairs, "duplicated_fragments": n_dup, "non_contiguous_reads": n_split}
    json.dump(params, open(os.path.join(a.outdir, "sim_params.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in params.items() if k != "cnvs"}))


if __name__ == "__main__":
    main()
