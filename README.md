# cryptbam：NGS BAM 分區加密

把比對好的 `.bam` 依基因區間分開加密，格式相容 GA4GH Crypt4GH。同一個加密檔，每位分析人員只解得開自己被授權的區間；reads 檔的深度經過縮放，真實深度另存一個檔、另一組 key，所以沒有深度權限的人無法從定序深度推測拷貝數變異（CNV）。

| 資料夾 | 內容 |
|---|---|
| [`cryptbam/`](cryptbam/) | 工具本體（`python -m cryptbam keygen / encrypt / decrypt / inspect`）、模擬與評估腳本、真實資料 demo。細節見 [cryptbam/README.md](cryptbam/README.md)、[cryptbam/demo/DEMO.md](cryptbam/demo/DEMO.md) |
| [`cryptbam_demo/`](cryptbam_demo/) | 精簡 demo：一位病人的 BAM（1000 Genomes HG00684，公開資料）、參考序列、三個風險基因 BED，照 [`demo.txt`](cryptbam_demo/demo.txt) 一步步執行 |

> 目前已完成的功能見 [docs/STATUS.md](docs/STATUS.md)；測試結果（資料、執行方式、計算方法、結果）見 [docs/results_current.md](docs/results_current.md)。

> 私鑰（`*.sec`、`keys/`）與輸出檔不在 repo 中；`cryptbam_demo/scripts/keygen.sh` 會產生 demo 用金鑰。

---

## 快速開始

需要 Linux 或 WSL（pysam 不支援 Windows）。

```bash
conda create -y -n cryptbam -c conda-forge -c bioconda python=3.11 pysam samtools bcftools numpy cryptography scikit-learn pip
conda activate cryptbam
pip install crypt4gh                      # 官方工具，用於相容性比對（可選）
git clone https://github.com/Explosion0w0/Cryptbam.git
cd Cryptbam && export PYTHONPATH=$PWD/cryptbam
cd cryptbam_demo && bash scripts/keygen.sh    # 接著照 demo.txt 執行
```

---

## 目前進度

| 項目 | 狀態 | 說明 |
|---|---|---|
| 分區加密（多把 data key + edit list） | ✅ 完成 | 依 BED 切段，每種存取類別一把 key，再用各讀者的 public key 包進 header |
| 重疊基因處理 | ✅ 完成 | BRCA1/BRCA2 同屬乳癌與卵巢癌，資料只存一份，key 發給兩種分析人員 |
| 跨界 read 切割與 metadata 清理 | ✅ 完成 | 在邊界切開；移除 soft clip、mate 資訊、MD/NM/MC/SA 標籤、`@PG CL`、`@CO` |
| 深度縮放（K 由使用者決定） | ✅ 完成 | 每個 gene set 可設 `depth`、`quantize_af`、`softclip` |
| 真實深度另存 | ✅ 完成 | `.depth.c4gh`（固定寬度二進位：gene set 每位置、背景每 100 bp），用另一組 key，由政策的 `coverage` 決定發給誰（目前的 9 位讀者政策：每位分析人員可讀自己 gene set 的深度，CNV 分析人員只有深度）；解密時可轉 bedGraph／bigWig |
| Crypt4GH 相容 | ✅ 完成 | 官方 `crypt4gh` 1.8.6 解出的位元組與本工具完全相同；samtools / bcftools 可直接讀 |
| 模擬資料評估 | ✅ 完成 | `scripts/evaluate.py`：已知 CNV 與變異，掃描不同 K |
| 真實資料 demo | ✅ 完成 | NA12878、HG00684（α 型海貧帶因者），`scripts/demo_real.sh` |
| 精簡 demo 資料夾 | ✅ 完成 | `cryptbam_demo/` + `demo.txt` + `view_range.sh` |
| IGV 視覺化 | ⚠️ 部分 | batch 檔與 igv.js 頁面已產生，尚未在 IGV 中實際確認畫面 |
| 量化比較（不加密 / Crypt4GH / cryptbam） | ✅ 完成 | 模擬（`sim_bench.py`）與真實資料（`real_bench.py`），結果見 [docs/results_current.md](docs/results_current.md) |
| 遮蔽偵測攻擊（Mask Detection）實驗 | ✅ 完成 | 遮蔽位置（政策）視為公開，測「病人哪裡沒有資料」：半模擬 5 輪、100 個同型合子缺失 exon。授權分析人員 precision／recall 1.00（0× 變成 N 仍是標記）；外部人員與其他分析人員只看得到大小，5 個樣本大小完全相同 |
| 背景區縮放 | ✅ 完成 | `--background-depth`（預設與 `--depth` 相同，10）；`scope` BED 限定背景範圍 |
| 依染色體平行加密 | ✅ 完成 | `--jobs`（預設 min(8, CPU 數)）；216 Mb、25 條 contig 的真實資料 8 個 worker 13.5 分（單一行程約 1.7 小時） |
| 效能量測（加解密時間） | ✅ 完成 | 完整 chr13 實測（`chrom_bench.py`）：背景縮放後加密 22.3 分、尖峰 RAM 602 MB、reads 檔 176.5 MB；單次執行 |

### Demo 的 gene set

| gene set | 區間（GRCh38） | 讀取權限 |
|---|---|---|
| breast_cancer | BRCA1、BRCA2、PALB2 | breast_analyst |
| ovarian_cancer | BRCA1、BRCA2、RAD51C | ovarian_analyst |
| a-thalassemia | α-globin 區 chr16:140–200 kb（HBZ–HBQ1） | thal_analyst |

三組的真實深度只發給 cnv_analyst；owner 可讀全部。原本的第三組是亨丁頓舞蹈症（HTT），因為公開資料中找不到 CAG 擴增樣本（都需申請），改成 α 型海貧：HG00684 有真實的 `--SEA` 缺失，也貼近台灣的臨床情境。

---

## 四項資安工程與做法

| 工程 | 要解決的問題 | cryptbam 的做法 | 狀態 |
|---|---|---|---|
| ① Coverage Protection | 定序深度洩漏 CNV | 授權區內重新產生每個位置剛好 K 條 reads，深度處處相同；真實深度另存、另一組 key | ✅ 對沒有深度權限的人有效（有深度權限的分析人員看得到自己授權區的 CNV） |
| ② Boundary Read Protection | 跨界 read 與 mate 資訊洩漏區外序列 | 在邊界切開 read；清掉 mate 位置、soft clip、MD/NM/MC/SA；header 只留 `@HD @SQ @RG` | ✅ |
| ③ File Size Protection | 從檔案或區段大小推測資料量 | 每段補齊到 64 KiB 加密區塊；gene set 與背景都縮放成 K 條，沒有資料的位置填 N，區段大小只跟座標有關（8 個模擬樣本的檔案大小完全相同） | ✅（讀者數量公開，已接受） |
| ④ Zero-Coverage Protection | 0× 暴露被遮蔽的區域 | 未授權區域不是填 0，而是根本不存在於解密結果中（沒有 key 就不解密）；遮蔽位置由政策決定，視為公開 | ⚠️ 授權區內的真實 0× 仍會變成 N：遮蔽偵測實測，授權分析人員可 100% 找出同型合子缺失 exon |

---

## 測試結果

目前版本的測試結果見：

[docs/results_current.md](docs/results_current.md)：每項測試使用的資料（真實或模擬、資料量）、執行方式、指標的計算方式與結果，包含安全性、CNV 保護、檔案大小推測、變異偵測、效能與 exon 延伸長度。

所有測試都用台大 4 個 WES panel + 3 組擴充疾病基因集（1,063 個基因）的政策；速度與資源以完整 chr13 實測為準。

---

## 遇到的問題

### 已解決

| 問題 | 解法 |
|---|---|
| 官方 crypt4gh ≤ 1.8.6 在「跳過長度剛好是 64 KiB 倍數」時解密失敗 | 每個區段開頭放 1 個所有人都跳過的 byte |
| htslib 要求 BGZF 的 XLEN = 6，padding 放在 gzip EXTRA 會讓索引查詢壞掉 | 改用只含空 deflate block 的 BGZF block 補齊 |
| 真實 GRCh38 header 有 3,366 條 contig，每條都切成至少 64 KiB 的段 | 只處理出現在 BED 或 `scope` 的 contig（背景保留真實 reads 時，另加有 reads 的 contig） |
| `_background` 大小與深度成正比，可推測 CNV | 背景區也縮放成每個位置 K 條（預設與 `--depth` 相同，10）；沒有資料的位置填 N，大小只由座標決定 |
| 背景縮放後 WES／區域資料會把整條染色體都補滿 | `scope` BED（`--scope` 或 policy 的 `"scope"`）限定背景範圍，例如外顯子捕捉區 |
| WGS 加密單一行程需 10 小時以上 | 依 contig 平行處理（`--jobs`，預設 min(8, CPU 數)），輸出與 jobs 無關 |
| 同一行程第二次平行加密會卡住 | BGZF 共用執行緒池被 fork 進 worker，但執行緒沒有跟過去；fork 後在子行程重設執行緒池 |
| 深度檔未壓縮（3.3 MB，比 reads 檔大） | 改為固定寬度二進位格式並壓縮 |
| 每個區段的 reads 全部載入記憶體 | 改成串流寫出 |
| 計算真實深度時一次配置整條染色體的陣列（chr1 約 2 GB） | 改成每 1 Mb 分段計算 |
| BED 的 contig 不在 BAM 裡（`17` vs `chr17`）就崩潰 | 跳過並警告 |
| pysam 不支援 Windows | 在 WSL Ubuntu 的 conda 環境執行 |
| 公開資料找不到 HTT CAG 擴增樣本 | 第三組 gene set 改為 α 型海貧 |
| Windows 換行會讓 `.sh` 在 WSL 壞掉 | `.gitattributes` 強制 LF |

### 尚未解決 / 已知限制

| 限制 | 影響 | 可能方向 |
|---|---|---|
| 讀者數量公開 | header 封包數透露有幾位讀者 | 已接受，不處理 |
| 背景保留真實 reads 時大小仍洩漏 | `--background-depth 0` 時 `_background` 大小與深度成正比 | 預設已縮放；只在 owner 需要真實背景 reads 時才用 0 |
| 分析人員看得到自己授權區內的 CNV | 目前政策讓分析人員讀自己 gene set 的真實深度（用來檢查定序品質），從深度找 CNV 的 AUROC 為 1.000；授權區外的深度仍是 0% 洩漏 | 不需要深度的讀者，把政策的 `coverage` 拿掉 |
| 等位基因比例洩漏 CNV | K=10 時 AUROC 0.792 | `quantize_af`，但不適合腫瘤低 VAF |
| 授權區真實 0× 會變成 N | 同型合子缺失仍看得出 | 尚無好解法；填參考序列會捏造結果 |
| 異型合子缺失區沒有異型合子 SNP | 可能從「一長段同型合子」推測缺失 | 尚未實測 |
| 縮放會漏掉部分 indel | K=10 時 indel 偵測率由 100% 降到 88.89%（SNP 不受影響） | 提高 K，或該區設 `depth: 0` |
| read pair 被拆開 | 結構變異 / 斷點證據消失 | 需要時該區設 `depth: 0` + `softclip: inside` |
| 竄改只在自己讀得到的段被偵測 | 別人的段被改，該分析人員不會發現 | owner 解密時可偵測 |
| header 是公開段 | `@RG` 樣本名所有人都看得到 | 可另行去識別化 |
| `owner_manifest.json` 是明文 | 加密紀錄檔，只給 owner；含每段平均真實深度（等於明文 CNV 資訊），解密不需要它，不可隨加密檔發布 | 改成加密或可選輸出 |
| owner 拿不到真實背景 reads | 背景縮放後，owner 解出的背景也是 K 條合成 reads；沒有資料的位置是 N | 需要時用 `--background-depth 0`（大小會洩漏） |
| `.bai` 不能明文發布 | 會透露每段資料量 | 讀者解密後自行建立 |
| samtools 不能直接讀 cryptbam 的 `.c4gh` | htslib-crypt4gh plugin 實測不支援 edit list | 先解密再讀，或用管線 `crypt4gh decrypt … \| samtools view -` |
| HG00684 的 BRCA1 變異未比對 ClinVar | 無法展示「找到致病變異」 | 比對 ClinVar；「乳癌病人」僅為情境設定 |

---

## 下一步

- [ ] Size Inference 擴大樣本數（目前模擬 8 個、半模擬 20 個，都來自合成資料或同一人），並改用多個 1000 Genomes 真實樣本
- [x] Mask Detection：遮蔽位置定義為公開，已實測（結果見 results_current.md 第 6 節）
- [ ] 實測「異型合子 SNP 消失」能否推測缺失
- [x] 預設 K 定為 10（gene set 與背景相同）
- [ ] `owner_manifest.json` 改為加密保存
- [ ] 在 IGV 中確認視覺化畫面
- [x] 加密改為串流、深度檔二進位化、解密時跳過別人的段
- [x] 背景區縮放（`--background-depth`，預設 K=10）與 `scope` 範圍
- [x] 依染色體平行加密（`--jobs`）
- [x] 讀者數量公開：已接受，不處理
- [ ] 下載 ClinVar 基因與疾病對照表，實際算出區段數、類別數與 header 大小

資料來源：1000 Genomes Project 30× 高覆蓋 GRCh38（NYGC），樣本 NA12878、HG00684；HG00684 的 `--SEA` 帶因狀態依一篇預印本的補充表，並以本專案的深度量測確認。
