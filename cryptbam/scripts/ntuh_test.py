#!/usr/bin/env python3
"""Realistic-scale test: NTUH clinical panels (one analyst per panel) on a real 30x BAM.

usage: python scripts/ntuh_test.py BAM WORKDIR
  BAM     real BAM covering the union of data/ntuh_panels/beds (e.g. NA12878 1000G slices)
  WORKDIR scratch dir for keys and encrypted output (keys are written there, never in the repo)
Writes WORKDIR/ntuh_results.json and prints a summary.
"""
import bisect
import json
import os
import resource
import statistics
import struct
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import pysam  # noqa: E402

from cryptbam import c4gh  # noqa: E402
from cryptbam.pipeline import encrypt  # noqa: E402
from cryptbam.regions import BACKGROUND, build_atoms, read_bed, readable  # noqa: E402

D = f"{ROOT}/data/ntuh_panels"


def keygen(pol, kd):
    os.makedirs(kd, exist_ok=True)
    for name, r in pol["recipients"].items():
        r["pubkey"] = f"{kd}/{name}.pub"
        if not os.path.exists(r["pubkey"]):
            os.system(f"cd {ROOT} && python -m cryptbam keygen {name} --outdir {kd} > /dev/null")


def merged(iv):
    out = []
    for c, s, e in sorted(iv):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return out


def outside(bam, allowed):
    """Reads (and aligned bases) not fully inside the allowed intervals."""
    idx = {}
    for c, s, e in merged(allowed):
        idx.setdefault(c, ([], []))
        idx[c][0].append(s)
        idx[c][1].append(e)
    n = out_r = out_b = 0
    for r in pysam.AlignmentFile(bam).fetch(until_eof=True):
        if r.is_unmapped:
            continue
        n += 1
        st, en = idx.get(r.reference_name, ([], []))
        i = bisect.bisect_right(st, r.reference_start) - 1
        if i < 0 or r.reference_end > en[i]:
            out_r += 1
            inside = max(0, min(r.reference_end, en[i]) - r.reference_start) if i >= 0 else 0
            out_b += r.reference_length - inside
    return n, out_r, out_b


def main(bam, wd):
    pol = json.load(open(f"{D}/policy.json"))
    for g in pol["gene_sets"].values():
        g["bed"] = f"{D}/{g['bed']}"
    keygen(pol, f"{wd}/keys")
    R = {"bam": bam, "bam_bytes": os.path.getsize(bam),
         "bam_reads": sum(s.mapped for s in pysam.AlignmentFile(bam).get_index_statistics())}

    # --- standard Crypt4GH: one key for the whole file (the baseline) ---
    t = time.time()
    with open(f"{wd}/standard.bam.c4gh", "wb") as f:
        c4gh.write(f, [("all", b"\0" + open(bam, "rb").read())], {"all": os.urandom(32)},
                   [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])
    R["standard"] = {"seconds": round(time.time() - t, 1), "bytes": os.path.getsize(f"{wd}/standard.bam.c4gh")}

    # --- cryptbam ---
    t = time.time()
    access, manifest = encrypt(bam, pol, f"{wd}/ntuh", log=lambda *_: None)
    R["cryptbam"] = {"seconds": round(time.time() - t, 1),
                     "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024),
                     "bytes": os.path.getsize(f"{wd}/ntuh.bam.c4gh"),
                     "depth_bytes": os.path.getsize(f"{wd}/ntuh.depth.c4gh")}
    for suf in ("bam", "depth"):
        R["cryptbam"][f"{suf}_header_packets"] = struct.unpack("<I", open(f"{wd}/ntuh.{suf}.c4gh", "rb").read(16)[12:16])[0]

    # --- atoms / classes ---
    b = pysam.AlignmentFile(bam)
    used = {s.contig for s in b.get_index_statistics() if s.mapped} | \
           {c for g in pol["gene_sets"].values() for c, _, _ in read_bed(g["bed"])}
    atoms = build_atoms({g: s["bed"] for g, s in pol["gene_sets"].items()},
                        [(c, n) for c, n in zip(b.references, b.lengths) if c in used], lambda *_: None)
    tgt = [a for a in atoms if a.labels]
    classes = sorted({a.cls for a in tgt})
    R["atoms"] = {"total": len(atoms), "in_panels": len(tgt), "background": len(atoms) - len(tgt),
                  "classes": len(classes),
                  "classes_by_n_panels": {k: sum(1 for c in classes if len(c.split("+")) == k)
                                          for k in sorted({len(c.split("+")) for c in classes})},
                  "atom_bp_median": statistics.median(a.end - a.start for a in tgt),
                  "atoms_under_150bp": sum(1 for a in tgt if a.end - a.start < 150)}
    run_bytes = [m["bytes"] for m in manifest]
    R["padding"] = {"runs": len(run_bytes), "runs_bytes": sum(run_bytes),
                    "min_segment_runs": sum(1 for x in run_bytes if x <= c4gh.SEG)}

    # --- per analyst: decrypt, keys received, leak check ---
    R["analysts"] = {}
    for name, r in pol["recipients"].items():
        if not r.get("reads"):
            continue
        cl = readable(r["reads"], classes + [BACKGROUND], r.get("background", False))
        allowed = [(a.contig, a.start, a.end) for a in atoms if a.cls in cl]
        out = f"{wd}/dec.{name}.bam"
        t = time.time()
        with open(f"{wd}/ntuh.bam.c4gh", "rb") as f, open(out, "wb") as o:
            st = c4gh.decrypt(f, o, c4gh.load_sk(f"{wd}/keys/{name}.sec"))
        sec = time.time() - t
        own = merged([(c, s, e) for g in r["reads"] if g != "*" for c, s, e in read_bed(pol["gene_sets"][g]["bed"])])
        n, out_r, out_b = outside(out, allowed)
        R["analysts"][name] = {"panels": r["reads"], "classes_readable": len(cl),
                               "own_bp": sum(e - s for _, s, e in own), "decrypt_s": round(sec, 2),
                               "segments_decrypted": st["decrypted"], "segments_skipped": st["skipped"],
                               "reads": n, "reads_outside_allowed": out_r, "bases_outside_allowed": out_b,
                               "bytes": os.path.getsize(out)}
        if name != "owner":
            os.remove(out)
        print(f"{name:34s} classes={len(cl):4d} reads={n:9d} outside={out_r} dec={sec:6.1f}s", flush=True)
    json.dump(R, open(f"{wd}/ntuh_results.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in R.items() if k != "analysts"}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:3])
