# 擴充後的疾病基因集（乳癌、卵巢癌、α 型地中海型貧血）

舊的 demo 只用 3 個乳癌基因、3 個卵巢癌基因和 α-globin 的一個窗。這裡把三個基因集擴充成「公開資料庫中與該疾病相關的所有基因」。產生程式：`scripts/disease_gene_sets.py`。

## 資料來源（2026-12-06／07 下載，原始檔放在 `raw/`，不放進 repo）

| 來源 | 檔案 | 網址 |
|---|---|---|
| ClinVar gene–condition 對照表 | `clinvar_gene_condition_source_id.tsv` | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id |
| ClinGen 基因–疾病關聯（gene-disease validity） | `clingen_gene_validity.csv`（檔案建立日 2026-12-06） | https://search.clinicalgenome.org/kb/gene-validity/download |
| Genomics England PanelApp | `panelapp_<id>.json` | https://panelapp.genomicsengland.co.uk/api/v1/panels/<id>/ |

## 納入規則：任一來源列出就納入

| 基因集 | ClinVar 疾病名稱（完全相符） | PanelApp 綠燈或黃燈基因 | ClinGen 等級 Moderate 以上 | 額外區域 |
|---|---|---|---|---|
| `breast_cancer` | Familial cancer of breast；Hereditary breast and ovarian cancer syndrome；Breast-ovarian cancer, familial, susceptibility to 1–5；Malignant neoplasm of breast；Neoplasm of breast | 158 Familial breast cancer v1.28、55 Breast cancer pertinent cancer susceptibility v2.17、635 Inherited breast cancer and ovarian cancer v3.3 | 疾病名稱含 breast | — |
| `ovarian_cancer` | Hereditary breast and ovarian cancer syndrome；Breast-ovarian cancer, familial, susceptibility to 1–5；Malignant neoplasm of ovary；Neoplasm of ovary | 143 Inherited ovarian cancer (without breast cancer) v5.3、117 Ovarian cancer pertinent cancer susceptibility v2.4、635 | 疾病名稱含 ovarian | — |
| `a-thalassemia` | Alpha-Thalassemia；Hemoglobin H disease；Acquired hemoglobin H disease；Alpha thalassemia X-linked intellectual disability syndrome；Alpha-thalassemia/intellectual disability syndrome；Thalassemia（只取 α-globin 基因簇的 HBA1、HBA2、HBZ） | 1397 Sickle cell, thalassaemia and other haemoglobinopathies v2.12（只取 α 基因） | 疾病名稱含 alpha thalassemia | α-globin 基因座 chr16:100,000–200,000（含 NPRL3 內的 MCS-R1–R4 增強子，以及 --SEA、--THAI、--FIL、-α3.7、-α4.2 等常見缺失） |

**排除的名稱**：「卵巢早衰」（premature ovarian failure／insufficiency）、「卵巢發育不全」等非癌症疾病；β 型地中海型貧血基因（HBB、HBB-LCR）。

## 結果

| 基因集 | 基因數 | 基因 |
|---|---|---|
| `breast_cancer` | 29 | AKT1 ATM ATRIP BARD1 BRCA1 BRCA2 BRIP1 CASP8 CDH1 CHEK2 CTNNA1 ESR1 HMMR KRAS NQO2 PALB2 PHB1 PIK3CA PPM1D PTEN RAD51 RAD51C RAD51D RAD54L RB1CC1 SLC67A1(=SLC22A18) STK11 TP53 XRCC3 |
| `ovarian_cancer` | 21 | AKT1 ATM BARD1 BRCA1 BRCA2 BRIP1 CDH1 CHEK2 CTNNB1 ERBB2 LLGL2 MLH1 MSH2 MSH6 OPCML PALB2 PIK3CA PMS2 PRKN RAD51C RAD51D |
| `a-thalassemia` | 4 + 1 區域 | ATRX HBA1 HBA2 HBZ + α-globin 基因座 |

每個基因的證據列在 `gene_sets.tsv`。

**注意：** ClinVar 的「Malignant neoplasm of breast／ovary」來自 OMIM 的體細胞突變條目，所以包含 AKT1、KRAS、PIK3CA、ESR1、ERBB2、OPCML 等以體細胞突變為主的基因。依「所有相關基因」的要求一併納入；如果只要遺傳性易感基因，可以只取 PanelApp 綠燈加上 ClinGen 的基因。

## BED

`beds/<design>/<set>.bed`，座標與名稱來自 GENCODE v43：

* `gene`：整個基因（GENCODE gene 範圍）。
* `cds_mane_20`：MANE Select 轉錄本的每個 CDS，往 5'、3' 各延伸 20 bp（與 `data/ntuh_panels/designs/cds_mane_20` 相同）。

α 型地貧的基因座區域在兩種設計中都會加入。

重新產生：

```bash
python scripts/disease_gene_sets.py ../gencode.v43.annotation.gtf
```
