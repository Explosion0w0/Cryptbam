# cryptbam 現況總整理：已完成的功能

日期：2026-12-07　測試結果（資料、執行方式、計算方法、結果）見 [results_current.md](results_current.md)。

## 1. 已完成的功能

### 1.1 加密與存取控制

| 功能 | 說明 | 程式 |
|---|---|---|
| 分區加密 | 依 BED 把基因體切成區段（atom）；每種存取類別一把 data key，用各讀者的 public key 包進 Crypt4GH header；每位讀者有自己的 edit list | `regions.py`、`c4gh.py`、`pipeline.py` |
| 重疊 gene set | 同一位置屬於多組時，資料只存一份，key 發給所有相關讀者 | `regions.py` |
| 跨界 read 切割與 metadata 清理 | 在區段邊界切開 read；移除 soft clip、mate 資訊、MD／NM／MC／SA 標籤、`@PG CL`、`@CO` | `transform.py` |
| 深度縮放 | gene set 區段內重新產生每個位置 K 條合成 reads（預設 K=10），可選 `quantize_af`、`softclip`、`depth: 0` | `transform.py` |
| 背景區 | gene set 以外的部分保留真實 reads，只有 owner 可讀 | `pipeline.py` |
| 兩種排列 | genomic（依座標）與 class（依存取類別，讀者的資料連續、解密較快） | `pipeline.py` |
| Crypt4GH 相容 | 官方 `crypt4gh` 1.8.6 解出的位元組與本工具完全相同 | `c4gh.py` |
| 解密跳過不可讀段 | 依 edit list 直接 seek 過不可讀的加密段 | `c4gh.py` |
| 每段補齊 64 KiB | 加上 1 byte 所有人都跳過的前導位元組，避開官方工具 64 KiB 倍數的 bug | `c4gh.py`、`bgzf.py` |

### 1.2 深度檔

| 功能 | 說明 |
|---|---|
| 真實深度另存 | `<輸出>.depth.c4gh`，用另一組 key；CNV 分析人員只拿得到 7 組 gene set 的部分，背景只有 owner 能讀 |
| 固定寬度二進位格式 | gene set 每位置 1 個 uint16；背景每 100 bp 1 個平均值（× 10）。大小只由座標決定，與深度值無關 |
| 解密時轉檔 | `decrypt --out x.bdg` 轉 bedGraph，`--out x.bw` 轉 bigWig |
| 選項 | `--depth-bin`（預設 1）、`--background-bin`（預設 100） |

### 1.3 全基因體規模

| 功能 | 說明 |
|---|---|
| 串流處理 | reads 邊讀邊輸出，RAM 不再隨區段大小增加（chr13 最大背景區 1,148 萬條 records，尖峰 RAM 168 MB） |
| 壓縮暫存檔 | 記錄暫存用 BGZF（4 執行緒），深度暫存用 zlib；不再需要的暫存檔立即刪除 |
| 多執行緒 BGZF 壓縮 | 最多 8 個執行緒，輸出位元組完全相同 |
| CRAM 輸入 | `--reference` |
| 暫存位置與執行緒 | `--tmpdir`（預設在輸出目錄旁）、`--threads` |

### 1.4 目標設計與政策

| 功能 | 說明 | 程式 |
|---|---|---|
| 台大 4 個 WES panel | 小兒心臟 446、腎臟 522、遺傳性癌症 191、ACMG SF v3.2 81 + G6PD 個基因 | `ntuh_panels.py`、`ntuh_beds.py` |
| 擴充疾病基因集 | 從 ClinVar、ClinGen、PanelApp 擴充：乳癌 29、卵巢癌 21、α 型地貧 4 個基因 + α-globin 基因座 | `disease_gene_sets.py` |
| 目標設計 | `cds_mane_N`（MANE CDS ± N bp）、`exon_mane_N`、整個基因等 | `targets.py`、`ntuh_exon_beds.py` |
| **依股別分開延伸** | acceptor（exon 5′ 側）與 donor（exon 3′ 側）可延伸不同長度；股別取自 GENCODE v43 GTF，− 股自動反向 | `targets.extend`、`flank_eval.py` |
| 7 組政策 | 9 位讀者（7 位分析人員 + CNV 分析人員 + owner），K=10 | `data/sim_ntuh/policy.json` |

### 1.5 評估腳本

| 腳本 | 內容 |
|---|---|
| `sim_bench.py` | 模擬資料測試：單一模擬樣本的洩漏、CNV 推測與變異偵測；8 個模擬樣本的檔案大小推測（深度相同、深度不同兩組） |
| `real_bench.py` | 真實與半模擬資料測試：NA12878 的洩漏（CDS 與整個基因兩種設計）、對照 GIAB 的變異偵測、真實 α 型海貧帶因者、exon CNV 偵測、20 個樣本的檔案大小推測 |
| `chrom_bench.py` | 完整染色體加解密、洩漏、深度轉檔 |
| `flank_eval.py` | exon 延伸長度：36 種設計的全基因體計算，以及 8 種設計的真實資料實測 |
| `benchmark.py` | 不加密 vs 一般 Crypt4GH vs cryptbam（3 組 gene set 的小型 demo） |
| `design_cost.py` | 目標設計的區段數、補齊空間、header 大小 |

### 1.6 只在本機保留、不放進 git 的部分

* 私鑰（`*.sec`、`keys/`）、所有輸出（`out/`）。
* 台大原始網頁、ClinVar／ClinGen／PanelApp 原始下載（`raw/`）。

---

## 2. 測試結果

見 [results_current.md](results_current.md)：資料、執行方式、計算方法、結果、殘餘風險與尚未測試的項目。
