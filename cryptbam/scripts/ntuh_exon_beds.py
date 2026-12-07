#!/usr/bin/env python3
"""NTUH panels -> exon / CDS-level BEDs from a GENCODE GTF, for several target designs.

usage: python scripts/ntuh_exon_beds.py GTF [OUTROOT]
Writes OUTROOT/<design>/<panel>.bed (default OUTROOT = data/ntuh_panels/designs) and prints
interval / base counts per design. Genes are matched by Ensembl gene id (genes_grch38.tsv), so
symbol renames between GENCODE releases do not drop genes.
"""
import csv
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "scripts"))
from cryptbam import targets  # noqa: E402
from ntuh_beds import ALIAS  # noqa: E402

D = f"{ROOT}/data/ntuh_panels"
# design -> keyword arguments of targets.gene_targets
DESIGNS = {
    "gene":            dict(unit="gene"),
    "exon_mane_20":    dict(unit="exon", transcripts="mane", flank5=20, flank3=20),
    "cds_mane_20":     dict(unit="cds", transcripts="mane", flank5=20, flank3=20),       # clinical core target
    "cds_mane_50_20":  dict(unit="cds", transcripts="mane", flank5=50, flank3=20),       # asymmetric: acceptor 50, donor 20
    "cds_mane_10":     dict(unit="cds", transcripts="mane", flank5=10, flank3=10),
    "cds_all_20":      dict(unit="cds", transcripts="basic", flank5=20, flank3=20),      # every basic transcript
    "cds_mane_20_promoter": dict(unit="cds", transcripts="mane", flank5=20, flank3=20, upstream=1000),  # tier 2
    "cds_mane_20_gap1k":    dict(unit="cds", transcripts="mane", flank5=20, flank3=20, merge_gap=1000),
    "cds_mane_20_gap5k":    dict(unit="cds", transcripts="mane", flank5=20, flank3=20, merge_gap=5000),
}


def main(gtf, outroot=f"{D}/designs"):
    ids = {r["gene"]: r["ensembl_id"] for r in csv.DictReader(open(f"{D}/genes_grch38.tsv"), delimiter="\t")}
    panels = list(csv.DictReader(open(f"{D}/panels.tsv", encoding="utf-8"), delimiter="\t"))
    want = {ids[ALIAS.get(g, g)] for p in panels for g in p["genes"].split(",") if ALIAS.get(g, g) in ids}
    gtf_genes = targets.read_gtf(gtf, want)
    summary = {}
    for name, kw in DESIGNS.items():
        os.makedirs(f"{outroot}/{name}", exist_ok=True)
        tot_n = tot_bp = 0
        missing = set()
        for p in panels:
            gl = [ids[ALIAS.get(g, g)] for g in dict.fromkeys(p["genes"].split(",")) if ALIAS.get(g, g) in ids]
            n, bp, miss = targets.write_bed(f"{outroot}/{name}/{p['panel_id']}.bed", gtf_genes, gl, **kw)
            tot_n += n
            tot_bp += bp
            missing |= set(miss)
        summary[name] = {"intervals": tot_n, "bases": tot_bp, "missing_in_gtf": sorted(missing), **kw}
        print(f"{name:24s} intervals={tot_n:7d} bases={tot_bp / 1e6:8.2f} Mb missing={len(missing)}")
    json.dump(summary, open(f"{outroot}/designs.json", "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
