#!/usr/bin/env python3
"""NTUH panels -> GRCh38 BEDs + cryptbam policy (one analyst per panel / indication).

Input : data/ntuh_panels/panels.tsv (scripts/ntuh_panels.py)
Output: data/ntuh_panels/genes_grch38.tsv   gene coordinates (Ensembl REST, cached)
        data/ntuh_panels/beds/<panel>.bed    gene spans (chr, start0, end, gene), +/- PAD bp
        data/ntuh_panels/policy.json         one gene set + one analyst per panel, plus cnv_analyst and owner
"""
import csv
import json
import os
import sys
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = f"{ROOT}/data/ntuh_panels"
PAD = 100  # flank around each gene span (splice sites / UTR edges)
# NTUH page symbol -> current HGNC symbol
ALIAS = {"C2orf71": "PCARE", "PROSC": "PLPBP", "WHR1": "STK19", "GPR98": "ADGRV1",
         "MTRNR1": "MT-RNR1", "MTTL1": "MT-TL1", "MTTS1": "MT-TS1", "STXBP": "STXBP1",
         "TBC1D2": "TBC1D24", "KARS": "KARS1", "C10orf2": "TWNK",
         # symbols Ensembl would resolve to a different gene, and NTUH typos
         "TAZ": "TAFAZZIN", "MCP": "CD46", "NTHFD1": "MTHFD1", "FXYD": "FXYD2"}
CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


def ensembl(symbols):
    out = {}
    for i in range(0, len(symbols), 500):
        req = urllib.request.Request(
            "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
            data=json.dumps({"symbols": symbols[i:i + 500]}).encode(),
            headers={"Content-Type": "application/json", "Accept": "application/json"})
        out.update(json.load(urllib.request.urlopen(req, timeout=120)))
    return out


def ensembl_xref(sym):
    url = f"https://rest.ensembl.org/xrefs/symbol/homo_sapiens/{sym}?external_db=HGNC;content-type=application/json"
    for x in json.load(urllib.request.urlopen(url, timeout=60)):
        if x.get("type") == "gene":
            req = urllib.request.Request(f"https://rest.ensembl.org/lookup/id/{x['id']}",
                                         headers={"Accept": "application/json"})
            r = json.load(urllib.request.urlopen(req, timeout=60))
            if r.get("seq_region_name") in CHROMS:
                return r
    return None


def main():
    panels = list(csv.DictReader(open(f"{D}/panels.tsv", encoding="utf-8"), delimiter="\t"))
    want = sorted({ALIAS.get(g, g) for p in panels for g in p["genes"].split(",")})
    cache = f"{D}/genes_grch38.tsv"
    coords = {}
    if os.path.exists(cache):
        for r in csv.DictReader(open(cache), delimiter="\t"):
            coords[r["gene"]] = (r["chrom"], int(r["start0"]), int(r["end"]), r["ensembl_id"])
    miss = [g for g in want if g not in coords]
    if miss:
        res = ensembl(miss)
        for g in miss:
            r = res.get(g)
            if not r or r.get("seq_region_name") not in CHROMS:
                r = ensembl_xref(g)
            if r:
                c = r["seq_region_name"]
                coords[g] = ("chrM" if c == "MT" else f"chr{c}", r["start"] - 1, r["end"], r["id"])
        with open(cache, "w") as f:
            f.write("gene\tchrom\tstart0\tend\tensembl_id\n")
            for g in sorted(coords):
                f.write("%s\t%s\t%d\t%d\t%s\n" % ((g,) + coords[g]))
    unresolved = [g for g in want if g not in coords]
    if unresolved:
        print("UNRESOLVED:", unresolved, file=sys.stderr)

    os.makedirs(f"{D}/beds", exist_ok=True)
    pol = {"gene_sets": {}, "recipients": {}}
    for p in panels:
        pid = p["panel_id"]
        rows = sorted({coords[ALIAS.get(g, g)] + (ALIAS.get(g, g),) for g in p["genes"].split(",")
                       if ALIAS.get(g, g) in coords})
        with open(f"{D}/beds/{pid}.bed", "w") as f:
            for c, s, e, _, g in rows:
                f.write(f"{c}\t{max(0, s - PAD)}\t{e + PAD}\t{g}\n")
        pol["gene_sets"][pid] = {"bed": f"beds/{pid}.bed", "depth": 10}
        pol["recipients"][f"{pid}_analyst"] = {"pubkey": f"keys/{pid}_analyst.pub", "reads": [pid]}
    pol["recipients"]["cnv_analyst"] = {"pubkey": "keys/cnv_analyst.pub", "coverage": ["*"]}
    pol["recipients"]["owner"] = {"pubkey": "keys/owner.pub", "reads": ["*"], "coverage": ["*"], "background": True}
    json.dump(pol, open(f"{D}/policy.json", "w"), indent=1)
    print(f"{len(want)} genes, {len(coords)} resolved, {len(panels)} BEDs + policy written")


if __name__ == "__main__":
    main()
