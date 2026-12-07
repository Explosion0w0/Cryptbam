#!/usr/bin/env python3
"""Parse NTUH Molecular Genetic Diagnostics Lab panel pages into gene lists.

Input : data/ntuh_panels/raw/*.html (downloaded from https://www.ntuh.gov.tw/gene-lab-mollab/)
Output: data/ntuh_panels/panels.tsv  (panel_id, test, indication, n_genes, genes, source_url)

Each disease indication ("懷疑病類") of an NTUH NGS order is one panel = one analyst role.
"""
import html
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = f"{ROOT}/data/ntuh_panels/raw"
BASE = "https://www.ntuh.gov.tw/gene-lab-mollab/Fpage.action?muid="
PAGES = {  # file: (order test, url muid&fid)
    "large.html": ("000X0227 NGS large range", "7709&fid=8265"),
    "middle.html": ("000X0244 NGS middle range", "7707&fid=8263"),
    "small.html": ("000X0245 NGS small range", "7708&fid=8264"),
    "epilepsy.html": ("000X0252 NGS middle range (epilepsy)", "4042&fid=3860"),
    "pgx.html": ("NGS middle range (pharmacogenomics)", "7970&fid=8716"),
    "tsc.html": ("000X0229 NGS large range (TSC)", "4037&fid=3855"),
    "deafness.html": ("000X0245 / WES deafness", "4040&fid=3858"),
    "hereditary_cancer.html": ("000X0250 hereditary cancer syndromes", "5422&fid=6026"),
    "cancer_drug.html": ("000X0253 cancer drug genes", "5423&fid=6027"),
}
SYM = re.compile(r"^[A-Z][A-Z0-9-]*[0-9A-Z]$|^[A-Z0-9]{2,}$")


def text(path):
    t = open(path, encoding="utf-8").read()
    t = re.sub(r"<script.*?</script>|<style.*?</style>|<!--.*?-->", "", t, flags=re.S)
    return t


def plain(t):
    s = html.unescape(re.sub(r"<br\s*/?>|</p>|</li>|</div>", "\n", t))
    s = re.sub(r"<.*?>", " ", s)
    s = re.sub(r"[ \t\xa0​]+", " ", s)
    return re.sub(r"\s*\n\s*", "\n", s)


def genes(s):
    """Gene symbols from a comma / 、 separated list; 'C2orf71 (PCARE)' -> C2orf71."""
    out = []
    for g in re.split(r"[,，、;]", s):
        g = re.sub(r"\(.*?\)|（.*?）", "", g).strip().split(" ")[0].strip(" .。")
        if g and re.match(r"^[A-Za-z0-9][A-Za-z0-9-]*$", g) and any(c.isalpha() for c in g) and len(g) <= 12:
            out.append(g)
    return out


def slug(s):
    m = re.search(r"\(([A-Za-z0-9&,\- ]+?)\)\s*(?:\(\d+.*?\))?\s*$", s)
    key = m.group(1) if m else re.sub(r"[^A-Za-z0-9]+", "_", s)
    return re.sub(r"[^A-Za-z0-9]+", "_", key).strip("_").lower()[:40]


def parse():
    panels = []
    for f, (test, uf) in PAGES.items():
        t = text(f"{RAW}/{f}")
        url = BASE + uf
        if f == "hereditary_cancer.html":
            tb = re.findall(r"<table.*?</table>", t, re.S)[1]
            g = [x for x in (plain(c).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", tb, re.S)) if x]
            panels.append(("hereditary_cancer", test, "遺傳性癌症症候群 Hereditary cancer syndromes", g, url))
            continue
        if f == "cancer_drug.html":
            tb = re.findall(r"<table.*?</table>", t, re.S)[1]
            cells = [plain(c).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", tb, re.S)]
            g = sorted({x for x in cells if x and SYM.match(x) and x not in ("CNV",)})
            panels.append(("cancer_drug", test, "癌症藥物基因 Cancer drug targets (hotspot/fusion/CNV)", g, url))
            continue
        s = plain(t)
        if f == "epilepsy.html":
            m = re.search(r"本檢測共篩選(\d+)個基因[：:](.*?)\n", s)
            panels.append(("epilepsy_dedicated", test, "癲癇專用 Epilepsy (dedicated)", genes(m.group(2)), url))
            continue
        if f == "pgx.html":
            m = re.search(r"【基因列表】\n(.*?)\n", s)
            panels.append(("pharmacogenomics", test, "藥物基因體 Pharmacogenomics", genes(m.group(1)), url))
            continue
        if f == "tsc.html":
            m = re.search(r"【基因列表】\n(.*?)\n", s)
            panels.append(("tsc", test, "結節硬化症 Tuberous sclerosis complex", genes(m.group(1)), url))
            continue
        if f == "deafness.html":
            for name, pat in (("deafness_48", r"聽損 \(48個基因\)】\n.*?\n(.*?)\n"),
                              ("deafness_728", r"聽損 \(728個基因\)】\n.*?\n(.*?)\n【")):
                m = re.search(pat, s, re.S)
                panels.append((name, test, f"聽損 Deafness ({name.split('_')[1]} genes)", genes(m.group(1).replace("\n", ",")), url))
            continue
        # large / middle / small: lines "中文 English (ABBR)： GENE, GENE"
        body = s[s.find("【各項懷疑病類之基因列表】"):s.find("【檢體需求】")]
        for line in body.split("\n")[1:]:
            if "：" not in line:
                continue
            name, gl = line.split("：", 1)
            g = genes(gl)
            if not g:
                print(f"  (no genes listed) {f}: {name.strip()} -> {gl.strip()[:60]}", file=sys.stderr)
                continue
            panels.append((slug(name), test, name.strip(), g, url))
    panels += parse_ngs_lab()
    return panels


NGS = "https://www.ntuh.gov.tw/gene-lab-ngs/Fpage.action?muid="
NBSC = "https://www.ntuh.gov.tw/gene-lab-nbsc/Fpage.action?fid=7929"


def parse_ngs_lab():
    """High-throughput Sequencing Lab (gene-lab-ngs): WES panels, Level 3, carrier screening,
    and the newborn screening center's Children 600 list (split by its category column)."""
    out = []
    s = plain(text(f"{RAW}/ngs_7660.html"))
    for name, gl in re.findall(r"\n([^\n]*?)套組基因列表[,，]共[^\n]*?[：:]\n([^\n]+)", s):
        m = re.search(r"\(([^)]+)\)", name)
        pid = "wes_" + re.sub(r"[^a-z0-9]+", "_", (m.group(1) if m else name).lower()).strip("_")
        g = genes(gl)
        if "G6PD" in name or "G6PD" in s[s.find(name):s.find(name) + 80]:
            g.append("G6PD")
        out.append((pid, "000X0262 WES (NGS lab) suspected-disease panel", name.strip(), g, NGS + "7660&fid=8219"))
    s = plain(text(f"{RAW}/ngs_7593.html"))
    m = re.search(r"粒線體DNA指定點位基因 及其他基因包括[:：]([^\n]+)", s)
    out.append(("level3_metabolic", "000X0125 Genetic analysis Level 3", "基因分析 Level 3 (metabolic panel + mtDNA hotspots)",
                genes(m.group(1)), NGS + "7593&fid=8084"))
    txt = subprocess.run(["pdftotext", f"{RAW}/ngs_carrier330.pdf", "-"], capture_output=True, text=True, check=True).stdout
    g = sorted({x for x in txt.split() if re.match(r"^[A-Z][A-Z0-9-]{1,11}$|^C[0-9]+orf[0-9]+$", x)})
    out.append(("wes_carrier_330", "WES carrier screening (NGS lab)", "全外顯子帶因篩檢 Carrier screening (330 genes)", g,
                "https://www.ntuh.gov.tw/ckfinder_file/gene-lab-ngs/files/全外顯子次世代定序帶因篩檢同意書附件_20251218_330(no_cancer).pdf"))
    t = text(f"{RAW}/nbsc_children600_genes.html")
    cat = {}
    for r in re.findall(r"<tr.*?</tr>", t, re.S):
        td = [plain(x).strip() for x in re.findall(r"<td[^>]*>(.*?)</td>", r, re.S)]
        if len(td) >= 2 and SYM.match(td[1].split()[0] if td[1] else ""):
            cat.setdefault(td[0], []).append(td[1].split()[0])
    for c, g in sorted(cat.items(), key=lambda x: -len(x[1])):
        out.append((f"children600_{c.lower()}", "Children 600 newborn genomic screening",
                    f"兒童疾病風險篩檢 Children 600 – {c}", g, NBSC))
    return out


if __name__ == "__main__":
    ps = parse()
    seen = {}
    with open(f"{ROOT}/data/ntuh_panels/panels.tsv", "w", encoding="utf-8") as out:
        out.write("panel_id\ttest\tindication\tn_genes\tgenes\tsource_url\n")
        for pid, test, name, g, url in ps:
            g = list(dict.fromkeys(g))
            if pid in seen:
                pid = f"{pid}_{test.split()[0].lower()}"
            seen[pid] = g
            out.write(f"{pid}\t{test}\t{name}\t{len(g)}\t{','.join(g)}\t{url}\n")
            print(f"{pid:32s} {len(g):4d}  {name[:50]}")
    allg = {x for g in seen.values() for x in g}
    print(f"{len(seen)} panels, {len(allg)} distinct genes")
