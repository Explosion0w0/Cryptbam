#!/usr/bin/env python3
"""Expand the demo gene sets (breast cancer, ovarian cancer, alpha-thalassemia) to every gene that
ClinVar, ClinGen or Genomics England PanelApp associates with the disease.

Inputs (data/disease_genes/raw, downloaded 2026-12-06/07, see data/disease_genes/README.md):
  clinvar_gene_condition_source_id.tsv  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id
  clingen_gene_validity.csv             https://search.clinicalgenome.org/kb/gene-validity/download
  panelapp_<id>.json                    https://panelapp.genomicsengland.co.uk/api/v1/panels/<id>/
Rules (a gene is in the set if ANY source lists it):
  ClinVar   condition name in CLINVAR[set] (exact, case-insensitive; "prefix*" = starts with)
  PanelApp  green (3) or amber (2) gene of a panel in PANELAPP[set]
  ClinGen   disease label matching CLINGEN[set] with classification Definitive / Strong / Moderate
  REGIONS   extra non-gene targets (alpha-globin locus incl. the MCS-R1..R4 enhancers)
Outputs (data/disease_genes):
  gene_sets.tsv                 set, gene, Ensembl id, location, evidence
  beds/<design>/<set>.bed       design = gene (GENCODE gene span) | cds_mane_20 (MANE CDS, +/-20 bp)
usage: python scripts/disease_gene_sets.py GTF
"""
import csv
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from cryptbam import targets  # noqa: E402

D = f"{ROOT}/data/disease_genes"
RAW = f"{D}/raw"
CLINVAR = {
    "breast_cancer": ["familial cancer of breast", "hereditary breast and ovarian cancer syndrome",
                      "breast-ovarian cancer, familial, susceptibility to*", "malignant neoplasm of breast",
                      "neoplasm of breast"],
    "ovarian_cancer": ["hereditary breast and ovarian cancer syndrome", "breast-ovarian cancer, familial, susceptibility to*",
                       "malignant neoplasm of ovary", "neoplasm of ovary"],
    "a-thalassemia": ["alpha-thalassemia", "hemoglobin h disease", "acquired hemoglobin h disease",
                      "alpha thalassemia x-linked intellectual disability syndrome",
                      "alpha-thalassemia/intellectual disability syndrome"],
}
# ClinVar "Thalassemia" (MONDO) mixes alpha and beta genes: keep only the alpha-globin cluster genes
CLINVAR_FILTERED = {"a-thalassemia": ("thalassemia", {"HBA1", "HBA2", "HBZ"})}
PANELAPP = {
    "breast_cancer": [158, 55, 635],      # Familial breast cancer; Breast cancer pertinent; Inherited breast and ovarian
    "ovarian_cancer": [143, 117, 635],    # Inherited ovarian (without breast); Ovarian pertinent; Inherited breast and ovarian
    "a-thalassemia": [1397],              # Sickle cell, thalassaemia and other haemoglobinopathies (alpha genes only)
}
PANELAPP_ONLY = {"a-thalassemia": {"HBA1", "HBA2", "HBZ", "HBM", "HBQ1"}}
CLINGEN = {"breast_cancer": r"breast", "ovarian_cancer": r"ovarian", "a-thalassemia": r"alpha thalassemia"}
CLINGEN_OK = {"Definitive", "Strong", "Moderate"}
# GRCh38 alpha-globin locus: NPRL3 introns (MCS-R1..R4, incl. HS-40) through HBQ1 and the common
# deletions (--SEA, --THAI, --FIL, -a3.7, -a4.2); also the window used by the earlier demo / R4 test.
REGIONS = {"a-thalassemia": [("chr16", 100000, 200000, "alpha-globin_locus")]}
# ClinVar / HGNC symbol -> GENCODE v43 gene_name
ALIAS = {"SLC67A1": "SLC22A18"}
DESIGNS = {"gene": dict(unit="gene"), "cds_mane_20": dict(unit="cds", transcripts="mane", flank5=20, flank3=20)}


def clinvar():
    out = {s: {} for s in CLINVAR}
    for r in csv.DictReader(open(f"{RAW}/clinvar_gene_condition_source_id.tsv", encoding="utf-8"), delimiter="\t"):
        gene = r["AssociatedGenes"] or r["RelatedGenes"]
        name = r["DiseaseName"].strip().lower()
        for s, pats in CLINVAR.items():
            hit = any(name.startswith(p[:-1]) if p.endswith("*") else name == p for p in pats)
            f = CLINVAR_FILTERED.get(s)
            if f and name == f[0] and gene in f[1]:
                hit = True
            if hit:
                out[s].setdefault(gene, set()).add(f"ClinVar:{r['DiseaseName']}")
    return out


def panelapp():
    out = {s: {} for s in PANELAPP}
    for s, ids in PANELAPP.items():
        for i in ids:
            p = json.load(open(f"{RAW}/panelapp_{i}.json", encoding="utf-8"))
            for g in p["genes"]:
                sym, lvl = g["gene_data"]["gene_symbol"], g["confidence_level"]
                if lvl in ("2", "3") and sym in PANELAPP_ONLY.get(s, {sym}):
                    tag = {"3": "green", "2": "amber"}[lvl]
                    out[s].setdefault(sym, set()).add(f"PanelApp:{i} {p['name']} v{p['version']} ({tag})")
    return out


def clingen():
    out = {s: {} for s in CLINGEN}
    rows = list(csv.reader(open(f"{RAW}/clingen_gene_validity.csv", encoding="utf-8")))
    hdr = next(i for i, r in enumerate(rows) if r and r[0] == "GENE SYMBOL")
    for r in rows[hdr + 2:]:
        if len(r) < 7:
            continue
        for s, pat in CLINGEN.items():
            if re.search(pat, r[2], re.I) and r[6] in CLINGEN_OK:
                out[s].setdefault(r[0], set()).add(f"ClinGen:{r[2]} ({r[6]})")
    return out


def main(gtf):
    ev = {s: {} for s in CLINVAR}
    for src in (clinvar(), panelapp(), clingen()):
        for s, genes in src.items():
            for g, e in genes.items():
                ev[s].setdefault(g, set()).update(e)
    names = {ALIAS.get(g, g) for s in ev for g in ev[s]}
    gtf_genes = targets.read_gtf(gtf, names)
    rows, summary = [], {}
    for s in ev:
        for g in sorted(ev[s]):
            x = gtf_genes.get(ALIAS.get(g, g))
            loc = f"{x['chrom']}:{x['start0']}-{x['end']}" if x else "not in GTF"
            rows.append([s, g, x["id"] if x else "", loc, "; ".join(sorted(ev[s][g]))])
        for design, kw in DESIGNS.items():
            os.makedirs(f"{D}/beds/{design}", exist_ok=True)
            path = f"{D}/beds/{design}/{s}.bed"
            n, bp, miss = targets.write_bed(path, gtf_genes, [ALIAS.get(g, g) for g in sorted(ev[s])], **kw)
            with open(path, "a") as f:
                for c, a, b, label in REGIONS.get(s, []):
                    f.write(f"{c}\t{a}\t{b}\t{label}\n")
            summary.setdefault(s, {})[design] = {"intervals": n + len(REGIONS.get(s, [])), "gene_bases": bp,
                                                 "missing": miss}
        summary[s]["genes"] = len(ev[s])
    with open(f"{D}/gene_sets.tsv", "w", encoding="utf-8") as f:
        f.write("set\tgene\tensembl_id\tlocation_grch38\tevidence\n")
        f.writelines("\t".join(r) + "\n" for r in rows)
    json.dump(summary, open(f"{D}/summary.json", "w"), indent=1)
    for s, v in summary.items():
        print(s, v["genes"], "genes:", " ".join(sorted(ev[s])))
        print("   ", {k: (v[k]["intervals"], v[k]["gene_bases"], v[k]["missing"]) for k in DESIGNS})


if __name__ == "__main__":
    main(sys.argv[1])
