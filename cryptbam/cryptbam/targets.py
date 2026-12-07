"""GTF -> target BED, with strand-aware 5' / 3' extension.

Units
  gene  one interval per gene (gene record span)
  exon  every exon of the selected transcripts
  cds   coding part of every exon (CDS records) of the selected transcripts:
        the "core target" of a clinical panel

Extensions are applied to every unit, in transcript orientation:
  flank5    bases added on the unit's 5' side   (+ strand: left, - strand: right)
  flank3    bases added on the unit's 3' side   (+ strand: right, - strand: left)
            for exon / cds units the 5' side is the splice acceptor and the 3' side
            the splice donor, so --flank5 20 --flank3 10 pads acceptors by 20 bp and
            donors by 10 bp.
  upstream  extra bases before the gene's first base (promoter side; once per gene)
  downstream extra bases after the gene's last base (once per gene)

Intervals of one gene that overlap, or whose gap is <= merge_gap, are merged:
merge_gap trades extra encrypted intron bases for fewer atoms (each atom costs at
least one 64 KiB Crypt4GH segment in each output file).
"""
import gzip
import re

TX_TAGS = {"mane": "MANE_Select", "canonical": "Ensembl_canonical", "basic": "basic"}
_ATTR = re.compile(r'(\S+) "([^"]*)"')


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_gtf(path, genes):
    """genes: set of gene names and/or Ensembl gene ids (version optional).
    -> {gene_key: {"chrom", "strand", "start0", "end", "name", "id", "tx": {tx_id: {"tags", "exon", "cds"}}}}"""
    want = {g.split(".")[0] for g in genes}
    out = {}
    for line in _open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t", 8)
        if f[2] not in ("gene", "transcript", "exon", "CDS"):
            continue
        a = {}
        tags = set()
        for k, v in _ATTR.findall(f[8]):
            if k == "tag":
                tags.add(v)
            else:
                a.setdefault(k, v)
        gid, name = a["gene_id"].split(".")[0], a.get("gene_name", "")
        key = gid if gid in want else name if name in want else None
        if key is None:
            continue
        g = out.setdefault(key, {"chrom": f[0], "strand": f[6], "name": name, "id": gid, "tx": {}})
        s, e = int(f[3]) - 1, int(f[4])
        if f[2] == "gene":
            g["start0"], g["end"] = s, e
            continue
        t = g["tx"].setdefault(a["transcript_id"], {"tags": set(), "exon": [], "cds": []})
        if f[2] == "transcript":
            t["tags"] = tags
        else:
            t["exon" if f[2] == "exon" else "cds"].append((s, e))
    return out


def pick_transcripts(g, mode):
    """mane -> MANE_Select, else Ensembl_canonical; canonical; basic; all."""
    tx = g["tx"]
    if mode == "all":
        return list(tx.values())
    if mode == "mane":
        sel = [t for t in tx.values() if "MANE_Select" in t["tags"]]
        return sel or [t for t in tx.values() if "Ensembl_canonical" in t["tags"]]
    return [t for t in tx.values() if TX_TAGS[mode] in t["tags"]]


def extend(s, e, strand, flank5, flank3):
    """Pad [s, e) by flank5 on its 5' side and flank3 on its 3' side (transcript orientation)."""
    left, right = (flank5, flank3) if strand == "+" else (flank3, flank5)
    return max(0, s - left), e + right


def merge(iv, gap=0):
    out = []
    for s, e in sorted(iv):
        if out and s - out[-1][1] <= gap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def gene_targets(g, unit="cds", transcripts="mane", flank5=0, flank3=0,
                 upstream=0, downstream=0, merge_gap=0):
    """-> [(start0, end)] for one gene record from read_gtf."""
    st = g["strand"]
    if unit == "gene":
        iv = [extend(g["start0"], g["end"], st, flank5, flank3)]
    else:
        iv = [extend(s, e, st, flank5, flank3) for t in pick_transcripts(g, transcripts)
              for s, e in t["exon" if unit == "exon" else "cds"]]
        if not iv and unit == "cds":            # non-coding gene: fall back to exons
            iv = [extend(s, e, st, flank5, flank3) for t in pick_transcripts(g, transcripts) for s, e in t["exon"]]
    if iv and (upstream or downstream):        # promoter / downstream once per gene, from the TSS / TES
        ex = [x for t in pick_transcripts(g, transcripts) for x in t["exon"]] if unit != "gene" else []
        lo, hi = (min(s for s, _ in ex), max(e for _, e in ex)) if ex else (g["start0"], g["end"])
        up, down = (upstream, downstream) if st == "+" else (downstream, upstream)
        iv += [x for x in ((max(0, lo - up), lo), (hi, hi + down)) if x[1] > x[0]]
    return [tuple(x) for x in merge(iv, merge_gap)]


def write_bed(path, gtf_genes, names, **kw):
    """names: gene keys (as given to read_gtf). Returns (n_intervals, n_bases, missing)."""
    rows, missing = [], []
    for n in names:
        g = gtf_genes.get(n.split(".")[0])
        if not g:
            missing.append(n)
            continue
        rows += [(g["chrom"], s, e, g["name"], g["strand"]) for s, e in gene_targets(g, **kw)]
    rows.sort(key=lambda r: (r[0], r[1]))
    with open(path, "w") as f:
        for c, s, e, nm, st in rows:
            f.write(f"{c}\t{s}\t{e}\t{nm}\t0\t{st}\n")
    return len(rows), sum(e - s for _, s, e, _, _ in rows), missing
