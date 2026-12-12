"""Whole-genome real-data benchmark: the complete NA12878 30x WGS CRAM (1000 Genomes high coverage,
ERR3239334, GRCh38 + alt/decoy/HLA), sim7 policy (7 gene sets, 9 recipients; analysts read reads and
true depth of their own gene set), scaled background over chr1-22, X, Y, M.

Same measurements as chrom_bench.py, on the whole primary assembly:
  standard Crypt4GH (streamed), cryptbam encrypt (wall, peak RSS, peak disk), owner / analyst decryption,
  per-analyst sequence / coverage leakage and retention (samtools bedcov over every atom),
  per-analyst depth-file leakage (judged against the analyst's own BED files), depth decryption.
Reads on alt / decoy / HLA contigs and unmapped reads are not in any atom: counted, not encrypted.

usage: python scripts/wgs_bench.py --work out/real_ntuh --ref out/real_ntuh/GRCh38.fa --jobs 8
Steps are resumable: an existing encryption (od/cb.owner_manifest.json) is reused.
"""
import argparse
import bisect
import json
import os
import sys
import threading
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cryptography.hazmat.primitives.ciphers.aead import ChaCha20Poly1305  # noqa: E402

from chrom_bench import DiskPeak, bedcov, timed  # noqa: E402
from cryptbam import c4gh, depthfmt  # noqa: E402
from cryptbam.regions import BACKGROUND, build_atoms, read_bed, readable  # noqa: E402
from real_bench import merged, pct, sh, sim7_policy, write_bed  # noqa: E402

PRIMARY_ALL = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
PRIMARY = list(PRIMARY_ALL)


def log(R, out, *msg):
    print(time.strftime("%H:%M:%S"), *msg, flush=True)
    json.dump(R, open(out, "w"), indent=1, ensure_ascii=False)


class MemPeak(threading.Thread):
    """Peak of (MemTotal - MemAvailable) over the whole machine, sampled every 2 s."""
    def __init__(self):
        super().__init__(daemon=True)
        self.base, self.peak, self.stop = self.used(), 0, False

    @staticmethod
    def used():
        m = dict(l.split(":") for l in open("/proc/meminfo"))
        return (int(m["MemTotal"].split()[0]) - int(m["MemAvailable"].split()[0])) * 1024

    def run(self):
        while not self.stop:
            self.peak = max(self.peak, self.used())
            time.sleep(2)


def standard_c4gh(src, dst, recipients):
    """Plain Crypt4GH of the whole CRAM, streamed (one key, one run: 1 junk byte + the file)."""
    n = 1 + os.path.getsize(src)
    key = os.urandom(32)
    aead = ChaCha20Poly1305(key)
    with open(src, "rb") as i, open(dst, "wb") as o:
        c4gh.write_header(o, [("all", n)], {"all": key}, [(pk, {"all"}) for pk in recipients])
        chunk = b"\0" + i.read(c4gh.SEG - 1)
        while chunk:
            nonce = os.urandom(12)
            o.write(nonce + aead.encrypt(nonce, chunk, None))
            chunk = i.read(c4gh.SEG)


def depth_blocks(path):
    with open(path, "rb") as f:
        for x in depthfmt.read(f):
            if x[0] != "header":
                yield x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--cram", default=None)
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--contigs", default=",".join(PRIMARY), help="smoke tests: a few contigs only")
    ap.add_argument("--tag", default="wgs")
    a = ap.parse_args()
    W, ref = os.path.abspath(a.work), os.path.abspath(a.ref)
    cram = os.path.abspath(a.cram or f"{W}/NA12878.final.cram")
    od, out = f"{W}/{a.tag}.class", f"{W}/{a.tag}_bench.json"
    PRIMARY[:] = a.contigs.split(",")
    os.makedirs(od, exist_ok=True)
    R = json.load(open(out)) if os.path.exists(out) else {}
    R.update({"input": "NA12878 30x WGS, complete CRAM (1000 Genomes high coverage, ERR3239334)", "layout": "class",
              "policy": "sim7 (cds_mane_20), analysts read reads + depth of their own gene set",
              "background": "scaled to K=10 over chr1-22, X, Y, M (scope)", "jobs": a.jobs})

    # input
    st = [l.split("\t") for l in sh(f"samtools idxstats {cram}").splitlines()]
    R["input_cram_GB"] = round(os.path.getsize(cram) / 2**30, 2)
    R["input_reads_mapped"] = sum(int(x[2]) for x in st)
    R["input_reads_mapped_primary"] = sum(int(x[2]) for x in st if x[0] in PRIMARY)
    R["input_reads_unmapped"] = sum(int(x[3]) for x in st)
    lens = {x[0]: int(x[1]) for x in st if x[0] != "*"}
    R["primary_bp"] = sum(lens[c] for c in PRIMARY)
    scope = write_bed([(c, 0, lens[c]) for c in PRIMARY], f"{od}/scope.bed")
    K = f"{W}/keys_sim7"
    pol = sim7_policy("cds_mane_20", K)
    for g, gs in pol["gene_sets"].items():         # smoke tests: gene sets on the chosen contigs only
        if a.contigs != ",".join(PRIMARY_ALL):
            gs["bed"] = write_bed([x for x in read_bed(gs["bed"]) if x[0] in PRIMARY], f"{od}/{g}.bed")
    pol["scope"] = scope
    json.dump(pol, open(f"{od}/policy.json", "w"))
    log(R, out, "input", R["input_cram_GB"], "GB", R["input_reads_mapped"], "mapped reads")

    # 1. standard Crypt4GH
    if "standard" not in R:
        t = time.time()
        standard_c4gh(cram, f"{od}/standard.c4gh", [c4gh.load_pk(r["pubkey"]) for r in pol["recipients"].values()])
        R["standard"] = {"encrypt_s": round(time.time() - t, 1), "GB": round(os.path.getsize(f"{od}/standard.c4gh") / 2**30, 2)}
        os.remove(f"{od}/standard.c4gh")
        log(R, out, "standard", R["standard"])

    # 2. cryptbam encrypt in its own process (RSS of the main process; workers are children)
    if not os.path.exists(f"{od}/cb.owner_manifest.json"):
        mon = DiskPeak(od)
        mon.start()
        code = (f"import json; from cryptbam.pipeline import encrypt; pol = json.load(open('{od}/policy.json')); "
                f"encrypt('{cram}', pol, '{od}/cb', log=lambda *a: None, layout='class', reference='{ref}', tmpdir='{od}', jobs={a.jobs})")
        t0 = time.time()
        mem = MemPeak()
        mem.start()
        sec, rss, _ = timed([sys.executable, "-c", code], env={**os.environ, "PYTHONPATH": ROOT})
        mon.stop = mem.stop = True
        mon.join()
        mem.join()
        R["cryptbam"] = {"encrypt_s": round(sec, 1), "largest_process_peak_rss_MB": round(rss, 1),
                         "system_memory_in_use_peak_GB": round(mem.peak / 2**30, 2),
                         "system_memory_in_use_before_GB": round(mem.base / 2**30, 2),
                         "peak_disk_in_outdir_GB": round(mon.peak / 2**30, 2), "started": time.ctime(t0)}
    man = json.load(open(f"{od}/cb.owner_manifest.json"))
    R.setdefault("cryptbam", {}).update({
        "reads_GB": round(os.path.getsize(f"{od}/cb.bam.c4gh") / 2**30, 3),
        "depth_MB": round(os.path.getsize(f"{od}/cb.depth.c4gh") / 2**20, 1),
        "timing": man["timing"], "atoms": len(man["atoms"]), "classes": len({x["class"] for x in man["atoms"]})})
    log(R, out, "cryptbam", R["cryptbam"])

    # 3. leakage / retention over every atom
    atoms = build_atoms({g: s["bed"] for g, s in pol["gene_sets"].items()}, [(c, lens[c]) for c in PRIMARY], lambda *x: None)
    write_bed([(x.contig, x.start, x.end) for x in atoms], f"{od}/atoms.bed")
    if "original_covered_positions" not in R:
        t = time.time()
        orig = bedcov(cram, f"{od}/atoms.bed", ref)
        json.dump(orig, open(f"{od}/orig_bedcov.json", "w"))
        R["bedcov_original_s"] = round(time.time() - t, 1)
        R["original_bases"], R["original_covered_positions"] = sum(x[0] for x in orig), sum(x[1] for x in orig)
        log(R, out, "original bedcov", R["bedcov_original_s"], "s")
    orig = json.load(open(f"{od}/orig_bedcov.json"))
    classes = sorted({x.cls for x in atoms if x.labels})
    rows = R.setdefault("recipients", {})
    for name, r in pol["recipients"].items():
        if name in rows:
            continue
        v = f"{od}/{name}.bam"
        t = time.time()
        try:
            with open(f"{od}/cb.bam.c4gh", "rb") as f, open(v + ".raw", "wb") as o:
                c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/{name}.sec"))
        except PermissionError:
            os.remove(v + ".raw")
            rows[name] = {"opens_reads": False}
            log(R, out, name, rows[name])
            continue
        t_dec = time.time() - t
        t = time.time()
        sh(f"samtools sort --no-PG -@4 -m 1G -T {od}/sort.{name} -o {v} {v}.raw && samtools index {v}")
        t_sort = time.time() - t
        os.remove(v + ".raw")
        cl = readable(r["reads"], classes + [BACKGROUND], r.get("background", False))
        allow = [x.cls in cl for x in atoms]
        t = time.time()
        cov = bedcov(v, f"{od}/atoms.bed", ref)
        t_cov = time.time() - t
        o_out_b = sum(o[0] for o, k in zip(orig, allow) if not k)
        o_out_p = sum(o[1] for o, k in zip(orig, allow) if not k)
        o_in_p = sum(o[1] for o, k in zip(orig, allow) if k)
        rows[name] = {"opens_reads": True, "role": r.get("role", ""), "classes": len(cl),
                      "authorized_bp": sum(e - s for _, s, e in merged([(x.contig, x.start, x.end) for x, k in zip(atoms, allow) if k])),
                      "reads": int(sh(f"samtools view -c {v}")), "reads_bytes": os.path.getsize(v),
                      "decrypt_s": round(t_dec, 2), "sort_index_s": round(t_sort, 1), "bedcov_s": round(t_cov, 1),
                      "seq_leak_pct": pct(sum(c[0] for c, k in zip(cov, allow) if not k), o_out_b),
                      "cov_leak_pct": pct(sum(c[1] for c, k in zip(cov, allow) if not k), o_out_p),
                      "retention_pct": pct(sum(c[1] for c, k in zip(cov, allow) if k), o_in_p),
                      "outside_bases_original": o_out_b, "outside_positions_original": o_out_p,
                      "authorized_positions_original": o_in_p}
        log(R, out, name, rows[name])

    # 4. depth file: who opens it, leakage judged against each analyst's own BEDs, values equal to the owner's
    if "depth" not in R:
        dep, owner_vals = {}, {}
        raw = f"{od}/owner.depth.raw"
        t = time.time()
        with open(f"{od}/cb.depth.c4gh", "rb") as f, open(raw, "wb") as o:
            c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/owner.sec"))
        dep["owner"] = {"decrypt_s": round(time.time() - t, 2), "binary_MB": round(os.path.getsize(raw) / 2**20, 1)}
        for c, s, e, b, vals in depth_blocks(raw):
            if b == 1:
                owner_vals[(c, s)] = np.asarray(vals)
        t = time.time()
        depthfmt.convert(raw, f"{od}/owner.depth.bw")
        dep["owner"].update(bw_s=round(time.time() - t, 1), bw_MB=round(os.path.getsize(f"{od}/owner.depth.bw") / 2**20, 1))
        os.remove(raw)
        for name, r in pol["recipients"].items():
            if name in ("owner",):
                continue
            raw = f"{od}/{name}.depth.raw"
            t = time.time()
            try:
                with open(f"{od}/cb.depth.c4gh", "rb") as f, open(raw, "wb") as o:
                    c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/{name}.sec"))
            except PermissionError:
                os.remove(raw)
                dep[name] = {"opens_depth": False}
                continue
            d = {"opens_depth": True, "decrypt_s": round(time.time() - t, 2)}
            gs = r.get("coverage") or []
            iv = {}
            for c, s, e in merged([x for g in gs for x in read_bed(pol["gene_sets"][g]["bed"])]):
                iv.setdefault(c, []).append((s, e))
            starts = {c: [s for s, _ in v] for c, v in iv.items()}
            out_vals = out_pos = got = same = auth = 0
            for c, s, e, b, vals in depth_blocks(raw):
                x = np.repeat(np.asarray(vals), b)[:e - s]
                m = np.zeros(e - s, bool)
                for j in range(max(0, bisect.bisect_right(starts.get(c, []), s) - 1), len(iv.get(c, []))):
                    p, q = iv[c][j]
                    if p >= e:
                        break
                    if q > s:
                        m[max(p, s) - s:min(q, e) - s] = True
                out_vals += int((~m).sum())
                out_pos += int(((~m) & (x > 0)).sum())
                got += int(m.sum())
                ov = owner_vals.get((c, s))
                if ov is not None and b == 1:
                    same += int((x[m] == ov[:e - s][m]).sum())
            auth = sum(e - s for v in iv.values() for s, e in v)
            d.update(authorized_bp=auth, outside_values_delivered=out_vals, outside_positions_with_depth=out_pos,
                     authorized_values_delivered=got, authorized_values_equal_owner=same)
            t = time.time()
            depthfmt.convert(raw, f"{od}/{name}.depth.bdg")
            d["bdg_s"] = round(time.time() - t, 1)
            os.remove(raw)
            dep[name] = d
            print(name, d, flush=True)
        R["depth"] = dep
        log(R, out, "depth done")
    log(R, out, "ALL DONE")


if __name__ == "__main__":
    main()
