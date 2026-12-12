# 模擬用政策：台大 4 個 WES panel + 3 個擴充疾病基因集

`policy.json`（`cds_mane_20` 設計）與 `policy_gene.json`（整個基因設計）的 gene set 與讀者都一樣，只有 BED 不同。

| 讀者 | 角色 | gene set | 基因數 | 來源 |
|---|---|---|---|---|
| `pediatric_cv_analyst` | 小兒心臟疾病分析人員 | `wes_pediatric_cv` | 446 | 台大 000X0262 小兒心臟疾病(Pediatric CV) |
| `renal_analyst` | 腎臟疾病疾病分析人員 | `wes_hypokalemia_renal_disease` | 522 | 台大 000X0262 腎臟疾病疾病(Hypokalemia/Renal disease)；網頁寫 523 個，但 KAL1 重複列出 |
| `hereditary_cancer_analyst` | 遺傳性癌症症候群分析人員 | `wes_hereditary_cancer` | 191 | 台大 000X0262 遺傳性癌症症候群(hereditary cancer) |
| `acmg_sf_analyst` | 與健康相關套組基因分析人員 | `wes_acmg_sf_v3_2` | 81 + G6PD | 台大 000X0262 與健康相關(ACMG SF v3.2) |
| `breast_analyst` | 乳癌分析人員 | `breast_cancer` | 29 | ClinVar、ClinGen、PanelApp（見 `../disease_genes`） |
| `ovarian_analyst` | 卵巢癌分析人員 | `ovarian_cancer` | 21 | 同上 |
| `thal_analyst` | 地中海型貧血分析人員 | `a-thalassemia` | 4 + α-globin 基因座 | 同上 |
| `cnv_analyst` | CNV 分析人員 | 只讀 7 組的真實深度檔 | — | — |
| `owner` | 資料擁有者 | 全部，含背景區 | — | — |

* 所有 gene set 都設 K=10。
* 7 位分析人員各自可讀自己 gene set 的 reads 與真實深度；`cnv_analyst` 只有深度、沒有 reads。因此分析人員能從深度看出自己 gene set 內的 CNV；若要擋住，把該讀者的 `coverage` 拿掉即可（reads 檔不受影響，但要重新加密）。
* 角色名稱沿用台大 panel 的名稱。
* 金鑰在執行時才產生，路徑由 `scripts/sim_bench.py` 或 `scripts/real_bench.py --policy sim7` 指定的工作目錄決定，不在 repo 中。

模擬資料由 `scripts/simulate_panels.py` 產生，benchmark 由 `scripts/sim_bench.py` 執行。
