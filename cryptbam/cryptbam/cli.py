"""python -m cryptbam keygen|bed|encrypt|decrypt|inspect  (see --help of each)."""
import argparse
import json
import os
import sys

from . import c4gh
from .pipeline import encrypt, load_policy


def main(argv=None):
    ap = argparse.ArgumentParser(prog="cryptbam")
    sub = ap.add_subparsers(dest="cmd", required=True)
    k = sub.add_parser("keygen", help="create NAME.sec / NAME.pub")
    k.add_argument("name")
    k.add_argument("--outdir", default="keys")
    b = sub.add_parser("bed", help="GTF -> target BED (gene / exon / cds units, strand-aware 5'/3' extension)")
    b.add_argument("--gtf", required=True, help="GENCODE / Ensembl GTF (.gtf or .gtf.gz)")
    b.add_argument("--genes", required=True, help="comma-separated names or Ensembl ids, or a file with one per line")
    b.add_argument("--out", required=True)
    b.add_argument("--unit", choices=["gene", "exon", "cds"], default="cds")
    b.add_argument("--transcripts", choices=["mane", "canonical", "basic", "all"], default="mane",
                   help="mane = MANE Select (falls back to Ensembl canonical)")
    b.add_argument("--flank5", type=int, default=0, help="bp added on each unit's 5' side (splice acceptor for exons)")
    b.add_argument("--flank3", type=int, default=0, help="bp added on each unit's 3' side (splice donor for exons)")
    b.add_argument("--upstream", type=int, default=0, help="bp before each gene's 5' end (promoter)")
    b.add_argument("--downstream", type=int, default=0, help="bp after each gene's 3' end")
    b.add_argument("--merge-gap", type=int, default=0, help="merge intervals of one gene closer than this")
    e = sub.add_parser("encrypt", help="BAM/CRAM -> PREFIX.bam.c4gh + PREFIX.depth.c4gh")
    e.add_argument("--bam", required=True)
    e.add_argument("--policy", required=True)
    e.add_argument("--out", required=True, help="output prefix")
    e.add_argument("--depth", type=int, default=10,
                   help="default scaling for gene sets without 'depth' in the policy (0 = real reads)")
    e.add_argument("--set-depth", action="append", default=[], metavar="GENESET=K",
                   help="override one gene set, e.g. --set-depth a-thalassemia=0 --set-depth breast_cancer=30")
    e.add_argument("--no-background", action="store_true", help="drop reads outside every BED")
    e.add_argument("--background-depth", type=int, default=None, metavar="K",
                   help="synthetic reads per position outside every BED (default: --depth; 0 = keep real reads)")
    e.add_argument("--scope", metavar="BED",
                   help="limit the background to these regions (e.g. the exome capture kit); gene sets are always kept")
    e.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1),
                   help="contigs processed in parallel (output does not depend on it)")
    e.add_argument("--layout", choices=["genomic", "class"], default="genomic",
                   help="class = one run per access class (much less padding for exon-level BEDs; output is unsorted)")
    e.add_argument("--reference", help="FASTA the input was aligned to (required for CRAM input)")
    e.add_argument("--tmpdir", help="directory for compressed stage files (default: next to --out)")
    e.add_argument("--threads", type=int, default=4, help="BGZF threads for the record stage")
    e.add_argument("--depth-bin", type=int, default=1, help="bp per stored depth value in gene-set regions")
    e.add_argument("--background-bin", type=int, default=100, help="bp per stored depth value (bin mean) elsewhere")
    for name, hlp in (("decrypt", "decrypt what this key may read"),
                      ("inspect", "try every segment with this key (audit)")):
        d = sub.add_parser(name, help=hlp)
        d.add_argument("--sk", required=True)
        d.add_argument("--in", dest="inp", required=True)
        if name == "decrypt":
            d.add_argument("--out", required=True,
                           help="for PREFIX.depth.c4gh: .bw/.bigwig -> bigWig, .bdg/.bedgraph -> bedGraph, else raw binary")
    a = ap.parse_args(argv)

    if a.cmd == "keygen":
        os.makedirs(a.outdir, exist_ok=True)
        c4gh.keygen(f"{a.outdir}/{a.name}.sec", f"{a.outdir}/{a.name}.pub")
    elif a.cmd == "bed":
        from . import targets
        names = [x.strip() for x in (open(a.genes).read().split() if os.path.exists(a.genes) else a.genes.split(","))
                 if x.strip()]
        g = targets.read_gtf(a.gtf, set(names))
        n, bp, miss = targets.write_bed(a.out, g, names, unit=a.unit, transcripts=a.transcripts, flank5=a.flank5,
                                        flank3=a.flank3, upstream=a.upstream, downstream=a.downstream,
                                        merge_gap=a.merge_gap)
        print(json.dumps({"intervals": n, "bases": bp, "missing": miss}))
    elif a.cmd == "encrypt":
        over = {s.split("=")[0]: int(s.split("=")[1]) for s in a.set_depth}
        access, _ = encrypt(a.bam, load_policy(a.policy, over), a.out, a.depth,
                            background=not a.no_background, layout=a.layout, reference=a.reference,
                            tmpdir=a.tmpdir, threads=a.threads, depth_bin=a.depth_bin,
                            background_bin=a.background_bin, background_depth=a.background_depth, jobs=a.jobs,
                            scope=a.scope)
        print(json.dumps(access, indent=1))
    else:
        from . import depthfmt
        conv = a.cmd == "decrypt" and a.out.lower().endswith((".bw", ".bigwig", ".bdg", ".bedgraph"))
        dst = a.out + ".raw" if conv else (a.out if a.cmd == "decrypt" else os.devnull)
        with open(a.inp, "rb") as f, open(dst, "wb") as o:
            print(json.dumps(c4gh.decrypt(f, o, c4gh.load_sk(a.sk), a.cmd == "decrypt")), file=sys.stderr)
        if conv:
            if depthfmt.is_depth(dst):
                depthfmt.convert(dst, a.out)
                os.remove(dst)
            else:
                os.replace(dst, a.out)


def run():
    try:
        main()
    except (PermissionError, ValueError, FileNotFoundError) as err:
        sys.exit(f"cryptbam: error: {err}")
