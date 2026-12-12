# cryptbam：NGS BAM 分區加密（相容 Crypt4GH）PoC

一個 `.bam` 會產生一個 `.bam.c4gh`。每個基因區間用不同的 data key 加密，data key 再用各分析人員的 public key 包進 header。
分析人員解密後，得到的是**只含自己區間**的合法 BAM，可以直接用 samtools / bcftools。
真實深度另外存成 `.depth.c4gh`（固定寬度二進位：gene set 每位置、背景每 100 bp），用另一組 key 加密；`decrypt --out x.bdg` 或 `x.bw` 會轉成 bedGraph／bigWig。官方 `crypt4gh decrypt` 解出的位元組與本工具完全相同。

## 使用

```bash
pip install pysam cryptography numpy           # 評估另需 scikit-learn、samtools、bcftools
python3 scripts/simulate.py --outdir data       # 模擬資料（含已知 SNP / indel / CNV）
python3 -m cryptbam keygen breast_analyst --outdir data/keys
python3 -m cryptbam encrypt --bam data/sample.bam --policy data/policy.json --out out/sample \
        [--depth 10] [--set-depth breast_cancer=20 --set-depth a-thalassemia=0] \n        [--background-depth 10] [--scope beds/scope.bed] [--jobs 8]
python3 -m cryptbam decrypt --sk data/keys/breast_analyst.sec --in out/sample.bam.c4gh --out breast.bam
crypt4gh decrypt --sk data/keys/breast_analyst.sec < out/sample.bam.c4gh > breast.bam   # 官方工具，結果相同
python3 -m cryptbam inspect --sk data/keys/thal_analyst.sec --in out/sample.bam.c4gh      # 稽核：這把 key 能開哪些 segment
bash scripts/run_demo.sh        # 一鍵展示
python3 scripts/compare.py      # 比較：不加密 / 一般 Crypt4GH / cryptbam，攻擊者能拿到什麼
python3 scripts/evaluate.py     # 掃描縮放程度 → out/results.md
```

### 真實資料 demo（NA12878，GRCh38）

```bash
bash scripts/fetch_demo_data.sh     # breast_cancer / ovarian_cancer / a-thalassemia 區間 ±5 kb + 海貧帶因者 HG00684，約 8 MB
PAUSE=1 bash scripts/demo_real.sh   # SAM↔BAM、三種做法比較、正確/錯誤金鑰、各身分差異、海貧帶因者的深度保護
bash scripts/igv_prep.sh            # 產生 IGV batch 檔與 igv.js 頁面用的 bedGraph
```

流程與實測結果見 `demo/DEMO.md`。

## 縮放程度由使用者決定

`policy.json` 中每個 gene set 各自設定，CLI 可以臨時覆寫：

```json
"gene_sets": {
  "breast_cancer":  {"bed": "beds/breast_cancer.bed",  "depth": 10},
  "ovarian_cancer": {"bed": "beds/ovarian_cancer.bed", "depth": 10, "quantize_af": true},
  "a-thalassemia":  {"bed": "beds/a-thalassemia.bed",  "depth": 20, "softclip": "inside"}
}
```

| 參數 | 意義 |
|---|---|
| `depth: 0` | 不縮放，只做跨界切割與清理（保留真實 reads 與深度） |
| `depth: K` | 依每個位置的鹼基比例重新產生剛好 K 條 reads，深度處處等於 K；等位基因比例的解析度為 1/K |
| `quantize_af` | 再把等位基因比例四捨五入成 0 / 0.5 / 1 |
| `softclip` | `drop`（預設）全部移除；`inside` 只保留投影仍在區間內的 soft clip |
| `--depth` | policy 沒寫 `depth` 時的預設值 |
| `--set-depth GS=K` | 執行時覆寫某個 gene set |
| `--background-depth K` | 背景區（gene set 以外，只有 owner 可讀）每個位置的合成 reads 數；預設等於 `--depth`（10）；`0` 保留真實 reads（背景大小會隨深度洩漏 CNV） |
| `--scope BED` | 限定背景範圍，例如外顯子捕捉區或 demo 的擷取區；也可寫在 policy 頂層 `"scope"`（路徑相對於 policy 檔）。gene set 一律保留 |
| `--jobs N` | 依 contig 平行加密的 worker 數，預設 min(8, CPU 數)；輸出與 N 無關 |

背景縮放時，沒有真實 reads 的位置也會產生 K 條 N reads（鹼基品質 2、MAPQ 0），所以檔案大小只由座標決定；owner 解出的背景是合成 reads，不是原始 reads。WES、panel 或只擷取部分區域的 BAM 請設 `scope`，否則整條染色體的背景都會被補滿。

同一段同時屬於多個 gene set、設定又不同時，採**最保守**的設定：取最小的非 0 K、任一方要求 quantize 就 quantize、soft clip 必須所有 gene set 都設 `inside` 才保留。

## 測試結果

目前版本的測試結果（資料、執行方式、計算方法、結果）見 [../docs/results_current.md](../docs/results_current.md)。

K 的取捨：只要開了縮放，reads 檔的深度就不再洩漏 CNV（政策 `coverage` 有給真實深度的人除外）；K 越大，等位基因比例越精細，對腫瘤低 VAF 變異越有用，但從等位比例推 CNV 也越準。預設 K=10（gene set 與背景相同），所有測試都用 K=10。

## 設計重點（review 指南）

| 檔案 | 行數 | 內容 |
|---|---|---|
| `c4gh.py` | ~285 | Crypt4GH：金鑰、header 封包、多 key writer、依 edit list 解密 |
| `bgzf.py` | ~65 | BGZF 壓縮，以及「精確大小」的空 BGZF padding |
| `regions.py` | ~70 | BED → atom → 存取類別（處理重疊） |
| `transform.py` | ~250 | 跨界切割、pileup 壓縮（縮放）、真實深度 |
| `pipeline.py` | ~390 | 明文版面與加密流程、policy、背景縮放、依 contig 平行 |
| `depthfmt.py` | ~155 | 深度檔的固定寬度二進位格式、轉 bedGraph／bigWig |
| `cli.py` | ~100 | 命令列 |

* **多 key**：Crypt4GH header 可以放多把 data key。每個讀者只打得開寄給自己的封包，也就只拿到自己類別的 key，外加一份 edit list，用來跳過沒有權限的 run。
* **重疊基因**：三個 BED 疊起來切成 atom，覆蓋集合相同的 atom 共用一把 key。例如 BRCA1 會變成類別 `breast_cancer+ovarian_cancer`，只存一份。
* **跨界 read**：在邊界切開；移除 soft clip、mate 資訊和 MD/NM/MC/SA 等 tag；header 只留 `@HD @SQ @RG`。
* **samtools 相容**：每個 run 是獨立的 BGZF block，並補齊到 64 KiB segment，任意子集合串接後仍是合法 BAM。

## 已知問題

1. 官方 crypt4gh ≤1.8.6 有 bug：要跳過的長度剛好是 64 KiB 的倍數時，會去解密被跳過的最後一段而失敗。我們在每個 run 開頭放 1 個所有人都會跳過的 byte 來繞過。
2. htslib 要求 BGZF 的 XLEN 等於 6，padding 不能放在 gzip EXTRA 欄位，否則 index 查詢會壞掉。改成用只含空 deflate block 的 BGZF block 補齊。
3. **檔案大小**：讀者從 edit list 算得出別人 run 的大小。預設下 gene set 與背景都縮放，大小只跟座標有關（8 個模擬樣本的檔案大小完全相同）；`depth: 0` 的區間與 `--background-depth 0` 的背景大小仍跟深度成正比。header 的封包數會透露讀者數量（已接受）。
4. 縮放後，等位基因比例仍會洩漏 CNV（真實 reads 半模擬：AUROC 0.792，原始 0.818）。`quantize_af` 可以藏住，但無法分析腫瘤的低 VAF 變異。
5. 0× 的位置會輸出 N：深度看不出來，但一整段 N 本身就透露「沒資料」。填參考序列會捏造假結果，所以不採用。
6. 切割後 read pair 變成 single-end，SV / 斷點證據會消失。需要看斷點或重複序列擴增的區間，請用 `depth: 0` 加 `softclip: inside`。
7. `.bai` 索引不可明文發佈，它會透露每段的資料量；讀者應在解密後自行建立。`<輸出>.owner_manifest.json` 同理：它是加密時的明文紀錄（各區段位置、類別、K、records 數、位元組數、平均真實深度與時間），解密不需要，只給 owner。
8. 只支援未加密的私鑰（`crypt4gh-keygen --nocrypt` 或本工具的 `keygen`）。

模擬資料採 hg38 座標，但序列是隨機產生的。三個 gene set 為 breast_cancer、ovarian_cancer、a-thalassemia；已知變異包含 BRCA1 異型合子缺失、BRCA2 重複、α-globin 的 `--SEA` 異型合子缺失（海貧帶因）與 HBZ 5 bp 缺失。BED 中 BRCA2 exon10-11 與 400 bp 小區間是測試用的虛構區間。
