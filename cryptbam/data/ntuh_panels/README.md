# 台大醫院 WES 疾病類別套組（測試用的存取政策）

目前所有測試的政策（`data/sim_ntuh/policy.json`）使用台大醫院高通量定序檢驗室「全外顯子定序 000X0262」的 4 個疾病類別套組，每個套組對應一位分析人員：

| 套組（gene set） | 基因數 | 分析人員 |
|---|---|---|
| `wes_pediatric_cv` 小兒心臟疾病 | 446 | 小兒心臟疾病分析人員 |
| `wes_hypokalemia_renal_disease` 低血鉀與腎臟疾病 | 522 | 腎臟疾病分析人員 |
| `wes_hereditary_cancer` 遺傳性癌症 | 191 | 遺傳性癌症症候群分析人員 |
| `wes_acmg_sf_v3_2` ACMG SF v3.2 | 81 + G6PD | 與健康相關套組基因分析人員 |

另外 3 組擴充疾病基因集（乳癌、卵巢癌、α 型海貧）在 [`../disease_genes/`](../disease_genes/)。

來源：`https://www.ntuh.gov.tw/gene-lab-ngs/Fpage.action?muid=7660&fid=8219`（2026-12-05／06 下載）。

## 檔案

| 檔案 | 內容 |
|---|---|
| `panels.tsv` | 基因清單：`panel_id`、醫令／檢測、疾病類別、基因數、基因清單、來源網址 |
| `genes_grch38.tsv` | 基因的 GRCh38 座標與 Ensembl gene id（Ensembl REST，0-based start） |
| `beds/<套組>.bed` | 整個基因範圍 ±100 bp |
| `designs/cds_mane_20/<套組>.bed` | MANE Select 轉錄本的每個 CDS exon 往兩側各延伸 20 bp（目前預設的加密單位） |
| `designs/gene/<套組>.bed` | 整個基因（「整個基因都縮放」的設計） |
| `designs/designs.json` | 每種設計的區段數與鹼基數 |

`panels.tsv` 與 `genes_grch38.tsv` 是 `scripts/flank_eval.py` 和 `scripts/ntuh_exon_beds.py` 的輸入。

## 重新產生

```
python scripts/ntuh_panels.py          # 需先把台大網頁下載到 raw/（不進 git：台大網站聲明禁止轉錄內容供人點閱）
python scripts/ntuh_beds.py            # 座標與 beds/
python scripts/ntuh_exon_beds.py gencode.v43.annotation.gtf   # designs/（需 GENCODE v43，不進 git）
```

## 整理時的修正

- 舊名換成現行 HGNC 名稱，例如 KAL1 由 Ensembl 對到 ANOS1。
- 網頁錯字：NTHFD1→MTHFD1、FXYD→FXYD2（腎臟套組）。
- 腎臟套組網頁寫 523 個，但 KAL1 重複列出，實際 522 個。

## 限制

- 每個疾病類別各給一位分析人員是假設；台大實際的人員分工未公開。
