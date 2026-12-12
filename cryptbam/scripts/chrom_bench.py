"""Whole-chromosome real-data benchmark: one complete chromosome of NA12878 30x WGS (1000 Genomes
high coverage, ERR3239334, GRCh38 + alt/decoy/HLA), CRAM input, sim7 policy (7 gene sets, 9 recipients).

Measures what a full-WGS run would cost, on 1/20-1/30 of it: encrypt wall time, peak RSS and peak
disk of the cryptbam pipeline (stage + body + outputs, sampled every 2 s), standard Crypt4GH, owner and
analyst decryption, and per-analyst leakage / retention over the WHOLE chromosome (samtools bedcov,
same definitions as real_bench.py R2).

usage: python scripts/chrom_bench.py --work out/real_ntuh --ref out/real_ntuh/GRCh38.fa --chrom chr13
"""
import argparse
import json
import os
import re
import subprocess
import sys
import threading
import time

import pysam

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cryptbam import c4gh, depthfmt  # noqa: E402
from cryptbam.regions import BACKGROUND, build_atoms, read_bed, readable  # noqa: E402
from real_bench import intersect, merged, pct, sh, sim7_policy, write_bed  # noqa: E402

CRAM = "https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram"


def du(path):
    n = 0
    for d, _, fs in os.walk(path):
        for f in fs:
            try:
                n += os.path.getsize(os.path.join(d, f))
            except OSError:
                pass
    return n


class DiskPeak(threading.Thread):
    def __init__(self, path):
        super().__init__(daemon=True)
        self.path, self.peak, self.stop = path, 0, False

    def run(self):
        while not self.stop:
            self.peak = max(self.peak, du(self.path))
            time.sleep(2)


def timed(cmd, cwd=None, env=None):
    """Run under /usr/bin/time -v -> (wall s, max RSS MB)."""
    r = subprocess.run(["/usr/bin/time", "-v"] + cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-3000:])
    wall = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)", r.stderr).group(1)
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", r.stderr).group(1))
    return sum(float(x) * 60 ** i for i, x in enumerate(reversed(wall.split(":")))), rss / 1024, r.stdout


def bedcov(aln, bed, ref):
    out = []
    for line in sh(f"samtools bedcov --reference {ref} -d 1 {bed} {aln}").splitlines():
        f = line.split("\t")
        out.append((int(f[-2]), int(f[-1])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--work", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--chrom", default="chr13")
    ap.add_argument("--layout", default="class", choices=["class", "genomic"])
    ap.add_argument("--json", default=None)
    ap.add_argument("--jobs", type=int, default=8, help="contigs encrypted in parallel")
    ap.add_argument("--background-depth", type=int, default=None, help="K outside the BEDs (default: same as gene sets; 0 = real reads)")
    a = ap.parse_args()
    W, ref, chrom = os.path.abspath(a.work), os.path.abspath(a.ref), a.chrom
    od = f"{W}/chrom_{chrom}.{a.layout}"
    os.makedirs(od, exist_ok=True)
    R = {"input": f"NA12878 30x WGS ({CRAM}), {chrom} only", "layout": a.layout, "policy": "sim7 (cds_mane_20)"}

    # 1. input: the whole chromosome as CRAM (htslib range requests on the EBI CRAM)
    cram = f"{W}/NA12878.{chrom}.cram"
    if not os.path.exists(cram + ".crai"):
        t = time.time()
        sh(f"cd {W} && samtools view -@4 -T {ref} -C -o {cram}.part {CRAM} {chrom} && mv {cram}.part {cram} "
           f"&& samtools index {cram}")
        R["download_s"] = round(time.time() - t, 1)
    st = sh(f"samtools idxstats {cram}").splitlines()
    mapped = sum(int(l.split("\t")[2]) for l in st if l.split("\t")[0] == chrom)
    R["input_cram_MB"] = round(os.path.getsize(cram) / 2**20, 1)
    R["input_reads_mapped"] = mapped
    R["chrom_bp"] = pysam.FastaFile(ref).get_reference_length(chrom)

    K = f"{W}/keys_sim7"
    pol = sim7_policy("cds_mane_20", K)
    # only this chromosome: every contig named in a BED is tiled completely (a scaled background
    # costs the same whether or not the input has reads there)
    for g, gs in pol["gene_sets"].items():
        gs["bed"] = write_bed([x for x in read_bed(gs["bed"]) if x[0] == chrom], f"{od}/{g}.{chrom}.bed")
    json.dump(pol, open(f"{od}/policy.json", "w"))
    R["jobs"], R["background_depth"] = a.jobs, a.background_depth

    # 2. standard Crypt4GH: one key, the CRAM as-is
    t = time.time()
    with open(f"{od}/standard.c4gh", "wb") as f:
        c4gh.write(f, [("all", b"\0" + open(cram, "rb").read())], {"all": os.urandom(32)},
                   [(c4gh.load_pk(r["pubkey"]), {"all"}) for r in pol["recipients"].values()])
    R["standard"] = {"encrypt_s": round(time.time() - t, 1), "MB": round(os.path.getsize(f"{od}/standard.c4gh") / 2**20, 1)}
    os.remove(f"{od}/standard.c4gh")

    # 3. cryptbam encrypt (CRAM in, --reference), separate process for RSS; disk sampled in od
    mon = DiskPeak(od)
    mon.start()
    code = (f"import json; from cryptbam.pipeline import encrypt; pol = json.load(open('{od}/policy.json')); "
            f"encrypt('{cram}', pol, '{od}/cb', log=lambda *a: None, layout='{a.layout}', reference='{ref}', tmpdir='{od}', jobs={a.jobs}, background_depth={a.background_depth})")
    sec, rss, _ = timed([sys.executable, "-c", code], env={**os.environ, "PYTHONPATH": ROOT})
    mon.stop = True
    mon.join()
    man = json.load(open(f"{od}/cb.owner_manifest.json"))
    R["cryptbam"] = {"encrypt_s": round(sec, 1), "peak_rss_MB": round(rss, 1), "peak_disk_in_outdir_MB": round(mon.peak / 2**20, 1),
                     "reads_MB": round(os.path.getsize(f"{od}/cb.bam.c4gh") / 2**20, 1),
                     "depth_MB": round(os.path.getsize(f"{od}/cb.depth.c4gh") / 2**20, 1),
                     "timing": man["timing"], "atoms": len(man["atoms"]),
                     "largest_atom": max(({"region": x["region"], "records": x["records"]} for x in man["atoms"]),
                                         key=lambda x: x["records"])}
    print(json.dumps(R, indent=1), flush=True)

    # 4. leakage / retention over the whole chromosome
    b = pysam.AlignmentFile(cram, reference_filename=ref)
    used = {chrom}
    atoms = build_atoms({g: s["bed"] for g, s in pol["gene_sets"].items()},
                        [(c, n) for c, n in zip(b.references, b.lengths) if c in used], lambda *x: None)
    universe = [(chrom, 0, R["chrom_bp"])]
    clipped = [(c, s, e, at.cls) for at in atoms for c, s, e in intersect([(at.contig, at.start, at.end)], universe)]
    write_bed([x[:3] for x in clipped], f"{od}/atoms.bed")
    t = time.time()
    orig = bedcov(cram, f"{od}/atoms.bed", ref)
    R["bedcov_original_s"] = round(time.time() - t, 1)
    R["original_bases"], R["original_covered_positions"] = sum(x[0] for x in orig), sum(x[1] for x in orig)
    classes = sorted({at.cls for at in atoms if at.labels})
    rows = {}
    for name, r in pol["recipients"].items():
        v = f"{od}/{name}.bam"
        t = time.time()
        try:
            with open(f"{od}/cb.bam.c4gh", "rb") as f, open(v + ".raw", "wb") as o:
                c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/{name}.sec"))
        except PermissionError:
            rows[name] = {"opens": False}
            os.remove(v + ".raw")
            continue
        t_dec = time.time() - t
        t = time.time()
        sh(f"samtools sort --no-PG -@4 -m 1G -o {v} {v}.raw && samtools index {v}")
        t_sort = time.time() - t
        os.remove(v + ".raw")
        if not r.get("reads"):
            rows[name] = {"opens": True, "decrypt_s": round(t_dec, 2)}
            continue
        cl = readable(r["reads"], classes + [BACKGROUND], r.get("background", False))
        allow = [x[3] in cl for x in clipped]
        t = time.time()
        cov = bedcov(v, f"{od}/atoms.bed", ref)
        t_cov = time.time() - t
        o_out_b = sum(o[0] for o, k in zip(orig, allow) if not k)
        o_out_p = sum(o[1] for o, k in zip(orig, allow) if not k)
        o_in_p = sum(o[1] for o, k in zip(orig, allow) if k)
        n_reads = int(sh(f"samtools view -c {v}"))
        rows[name] = {"opens": True, "role": r.get("role", ""), "classes": len(cl),
                      "authorized_bp": sum(e - s for _, s, e in merged([x[:3] for x, k in zip(clipped, allow) if k])),
                      "reads": n_reads, "decrypt_s": round(t_dec, 2), "sort_index_s": round(t_sort, 1),
                      "bedcov_s": round(t_cov, 1),
                      "seq_leak_pct": pct(sum(c[0] for c, k in zip(cov, allow) if not k), o_out_b),
                      "cov_leak_pct": pct(sum(c[1] for c, k in zip(cov, allow) if not k), o_out_p),
                      "retention_pct": pct(sum(c[1] for c, k in zip(cov, allow) if k), o_in_p),
                      "outside_bases_original": o_out_b, "outside_positions_original": o_out_p,
                      "authorized_positions_original": o_in_p}
        print(name, rows[name], flush=True)
        if name != "owner":
            for x in (v, v + ".bai"):
                os.remove(x)
    R["recipients"] = rows
    # depth file: decrypt (binary) and convert, per reader
    dep = {}
    for name, fmt in (("cnv_analyst", "bdg"), ("cnv_analyst", "bw"), ("owner", "bdg"), ("owner", "bw")):
        raw = f"{od}/{name}.depth.raw"
        t = time.time()
        with open(f"{od}/cb.depth.c4gh", "rb") as f, open(raw, "wb") as o:
            c4gh.decrypt(f, o, c4gh.load_sk(f"{K}/{name}.sec"))
        t_dec = time.time() - t
        t = time.time()
        depthfmt.convert(raw, f"{od}/{name}.depth.{fmt}")
        dep[f"{name}.{fmt}"] = {"decrypt_s": round(t_dec, 2), "binary_MB": round(os.path.getsize(raw) / 2**20, 2),
                                "convert_s": round(time.time() - t, 1),
                                "out_MB": round(os.path.getsize(f"{od}/{name}.depth.{fmt}") / 2**20, 2)}
        print(name, fmt, dep[f"{name}.{fmt}"], flush=True)
        os.remove(raw)
    R["depth_decrypt"] = dep
    out = a.json or f"{W}/chrom_bench_{chrom}.{a.layout}.json"
    json.dump(R, open(out, "w"), indent=1)
    print(json.dumps(R, indent=1))


if __name__ == "__main__":
    main()
