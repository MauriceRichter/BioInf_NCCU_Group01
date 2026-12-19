# 分析流程規劃：步驟、輸入輸出、NOISeq vs DESeq2（草稿，給 yunyi 和 Codex 一起看）

> 寫於 2026-12-15，作者 Claude，供 yunyi 和 Codex 一起討論。
> 「已確認的事實」以 `AGENTS.md` 為準；這份是**流程規劃和建議**，標了「建議」或「待查」的地方都還沒決定。
> 每段結尾的「給 Codex」是希望 Codex 特別幫忙檢查或提出不同意見的地方。

## 0. 一句話目標

找出 *D. sechellia*（Dsec）觸角裡，表現量和 *D. simulans*（Dsim）、*D. melanogaster*（Dmel）都明顯不同的基因。
再看這些基因裡，化學感受基因（Obp、Or、Ir、Gr）是不是特別多，並和論文的 231 個基因比較。

## 1. 目前狀態（2026-12-15）

| 步驟 | 狀態 |
|---|---|
| 1 下載 FASTQ | 已在 AUP 伺服器完成目前樣本表中的 20 個 runs；原始 reads 保留在伺服器 |
| 2 品質檢查 | FastQC 與 MultiQC 報告已放在 `results/qc/` |
| 3 參考基因組 | FlyBase 參考資料已準備好供比對與計數；大型索引與中間檔留在伺服器 |
| 4–5 | 比對與 featureCounts 已完成；每個物種的 run 輸出仍留在伺服器資料目錄 |
| 6 | 已完成：Dsec/Dsim 合併得到 10,022 個完整 ortholog，排除 13 個不完整項目；報告中的 merge 未加入 Dmel |
| 7 | 已完成：四份 NOISeq 與兩份 DESeq2 結果表已追蹤於 `results/differential/` |
| 8 | 摘要表與圖已追蹤於 `results/`；修正嚴格基因符號比對後，需重新產生 family heatmaps |
| 環境 | 完整流程使用 AUP 上的 Pixi 執行；版本資訊記錄於追蹤的 sessionInfo 檔案 |

## 2. 整體流程：每一步的輸入、輸出、存放位置

| # | 步驟 | 輸入 | 輸出（存放位置） | 工具 | 語言 |
|---|---|---|---|---|---|
| 0 | 樣本清單 | GEO / SRA | `data/metadata/sample_sheet_template.csv` | 手寫 | — |
| 1 | 下載 ✅ | 樣本清單 | `data/raw/SRR*_1.fastq.gz`、`_2.fastq.gz`（40 個，約 120 GB） | prefetch、fasterq-dump | [`s1_s2_prepare_data.py`](../code/s1_s2_prepare_data.py) |
| 2 | 品質檢查 | FASTQ | `results/qc/fastqc/*.html`、`results/qc/multiqc_report.html` | FastQC、MultiQC | [`s1_s2_prepare_data.py`](../code/s1_s2_prepare_data.py) |
| 3 | 參考基因組 | FlyBase（s3ftp） | `data/reference/<物種>/` 的 FASTA、GFF → `.gtf` → HISAT2 索引 | gffread、hisat2-build | 命令列 |
| 4 | 比對 | FASTQ ＋ 該物種索引 | `data/processed/alignments/SRR*.bam`（每個 run 幾 GB）；比對率寫到 `results/qc/` | HISAT2、samtools | 命令列 |
| 5 | 計數 | BAM ＋ 該物種 GTF | `results/counts/<物種>_counts.tsv`（列＝基因，欄＝run） | featureCounts | 命令列 |
| 6 | 合併 | 三張計數表 ＋ ortholog CSV ＋ 樣本清單 | `results/counts/ortholog_counts.tsv`（列＝ortholog，欄＝樣本） | 自己寫 | Python |
| 7 | 差異表現 | 合併表 ＋ 樣本清單 | `results/differential/<方法>_<比較>.tsv` | NOISeq / DESeq2 | R |
| 8 | 解讀 | 第 7 步結果 ＋（可選）化學感受 ortholog 清單和論文基因清單 | 摘要／富集表放 `results/step8/`；圖放 `results/figures/` | [`s8_interpret_results.R`](../code/s8_interpret_results.R)、[`s8_heatmaps.R`](../code/s8_heatmaps.R) | R |

第 3–5 步每個物種各做一次：每個物種的 reads 只比對到**自己物種**的基因組。

### 什麼放在哪裡

- **只放 AUP、不進 git**（太大）：`data/raw/`、`data/reference/` 的基因組、`data/processed/`（BAM 等）、`data/test/`。
- **進 git**：
  - `code/` 的所有程式。
  - `data/metadata/` 和 `data/reference/SOURCES.tsv`。
  - `results/` 的小檔案：計數表、差異基因表、圖。
  - 每一步的版本和來源紀錄。

  別人拿到程式和樣本清單，就能重跑一次，這就是報告要講的「可重現性」。

### 程式怎麼串（建議）

```
code/
  s1_s2_prepare_data.py         第 1–2 步（已有）
  s3_download_reference.py      第 3 步前半（已有）
  make_test_data.py             小測試資料（已有）
  01_prepare_reference.sh       第 3 步後半：GFF → GTF、建 HISAT2 索引
  s4_s5_align_and_count.py      第 4–5 步
  s6_merge_orthologs.py         第 6 步
  s7_differential_expression.R  第 7 步
  s8_interpret_results.R        第 8 步
  s8_heatmaps.R                 第 8 步 heatmap
run_all.sh                      依序呼叫上面每一個；可以指定 --raw-dir data/test/raw 跑小資料
```

- **每一步只讀上一步寫出的檔案**：Python 和 R 透過 TSV 表格溝通，不直接互相呼叫。
- **所有指令都在 pixi 環境裡跑**（`pixi run ...`），Mac 和 AUP 的工具版本才會一致。
- **先用小測試資料在 Mac 上把流程寫通，再到 AUP 上跑完整資料。**
- 流程變複雜之後，可以改用 Snakemake：它能接續中斷的流程，也能同時呼叫 Python 和 R。現在先用 shell 腳本就夠了。

### 第 8 步：結果解讀與視覺化

- [`s8_interpret_results.R`](../code/s8_interpret_results.R) 彙整第 7 步結果，
  繪製 NOISeq M-D 圖、DESeq2 volcano plot，以及 NOISeq 男女基因集合的
  Venn 風格重疊圖。這些是用來比較結果的原創圖，不是論文圖檔的複製。
- 論文的 231 個基因是四個物種×性別比較的交集（147 上調、84 下調）。
  本專案的比較範圍不同，其中一組是 Dsec 的採樣地比較，因此不能把結果
  數量視為直接重現 231 個基因。
- 化學感受基因富集需要手動整理 `ortholog_id` 與 `family` 欄位的 TSV
  （family 為 Obp、Or、Ir、Gr）。腳本以第 6 步所有已測 ortholog 為背景，
  執行單尾 Fisher exact test 並對多項檢定做 BH 校正。若未提供清單，
  報告會明確註明未執行富集，不會猜測基因家族。

## 3. 各步驟的細節和建議

### 第 3 步：參考基因組

- 用 `gffread <gff> -T -o <gtf>` 把 GFF 轉成 GTF。
- 舊版 FlyBase 的 GFF 裡有很多不是基因的 feature，例如序列比對結果。我們下載的已經是 `no-analysis` 版，比較乾淨。
  - **待查**：轉出來的 GTF 裡，`gene_id` 是不是 FBgn。
- **待查**：FASTA 的染色體名稱和 GFF 的第一欄要一致，不然計數會是 0。
- Dsim 版本仍待決定（r1.3 或 r1.4）。換版本只要改 `s3_download_reference.py` 裡的 `RELEASES`。

### 第 4 步：比對（建議 HISAT2，不用 TopHat2）

- **理由**：
  - HISAT2 是 TopHat2 的後繼工具，同一個團隊開發，速度快很多。
  - 論文用的 TopHat 2.0.6 已經裝不到同一個版本，TopHat2 還需要 Python 2。
  - 用 HISAT2 的「改變」可以在報告裡說明，當作延伸的一部分。
- 每個 run 是 paired-end：`hisat2 -x <index> -1 R1 -2 R2 | samtools sort -o SRR.bam`。
- 每個 run 的比對率（HISAT2 的 summary）要記下來，報告會用到。

### 第 5 步：計數（featureCounts）

- paired-end 要加 `-p --countReadPairs`。
- **待查**：資料的 strandedness（定序時有沒有保留 RNA 的方向）。
  - 做法：在小測試資料上分別用 `-s 0`、`-s 1`、`-s 2` 跑一次，看哪個的計數最多。
  - 論文是 2012 年左右的 Illumina 資料，很可能是 unstranded（`-s 0`），但要實測確認。
- 先以 **run（lane）為單位**計數，不要提早合併 lane。後面要用 NOISeq 還是 DESeq2，lane 的處理方式不同（見第 4 節）。

### 第 6 步：合併三物種

- 用 ortholog CSV（`#gene,Dmel,Dsec,Dsim`）把三張計數表對齊。
- 沒有出現在 CSV 裡的基因不納入，CSV 對不上的幾個 ID 要列出來記錄。
- 輸出要帶著樣本資訊（物種、品系、性別、library_id、lane），方便第 7 步使用。

## 4. 實驗設計和 NOISeq vs DESeq2

### 4.1 我們的資料到底有幾個「獨立樣本」

rep1–3 是同一個 library 的三條 lane，屬於技術重複。每個性別的獨立生物樣本（library）數量如下：

| 組別 | 生物樣本（每個性別） | 每個 library 的 lane |
|---|---|---|
| Dsec（台灣 Tuson ＋ 日本 k-s10） | 2 | 3 |
| Dsim（日本） | 1 | 3 |
| Dmel（台灣） | 1 | 1 |

### 4.2 論文的比較方式（出處見 `AGENTS.md`）

- 公、母**分開**比較，共 4 組：Dmel♂ vs Dsec♂、Dmel♀ vs Dsec♀、Dsim♂ vs Dsec♂、Dsim♀ vs Dsec♀。
- 231 個基因是在這 4 組比較裡**全部**都顯著的基因。
- 門檻：NOISeq q ≥ 0.95，FPKM ≥ 0.05 才算「有表現」。

所以每一組比較，其實是「Dsec 2 個 library」對「Dsim 1 個 library」或「Dmel 1 條 lane」。

### 4.3 兩個方法的差別

| | NOISeq | DESeq2 |
|---|---|---|
| 設計給什麼情況 | 沒有或很少生物重複 | 有生物重複（最好每組 ≥ 3） |
| 怎麼估計「自然差異」 | 用技術重複，或用模擬（NOISeq-sim） | 用同一組裡生物重複之間的差異 |
| 輸入 | 計數或 FPKM 都可以 | 只能用原始整數計數 |
| lane 怎麼處理 | 可以直接當技術重複 | 要先把同一個 library 的 lane 加總（`collapseReplicates`），不能當成生物重複 |
| 和論文的關係 | 論文用的方法 | 不同方法 |
| 用在我們的資料 | 符合它的設計 | 每組比較是 2 vs 1，只有 Dsec 那組能估計差異，結果比較不可靠 |

### 4.4 怎麼選：三個問題

1. **目的是重現還是延伸？** 要和論文的 231 個基因公平比較，就該用同一個方法（NOISeq）。換了方法，結果不同時，分不清是資料還是方法造成的。
2. **每組有沒有足夠的生物重複？** 沒有。Dsim、Dmel 每個性別只有 1 個，DESeq2 估計差異的基礎很弱。
3. **lane 怎麼處理？** NOISeq 可以照論文做法；DESeq2 要先合併 lane。

### 4.5 我的建議（還沒決定，要 yunyi 和組員同意）

- **NOISeq 當主要的重現分析**：照論文做 4 組比較，取交集，和 231 個基因比較。
- **DESeq2 當延伸**：同樣的 4 組比較，lane 先合併。報告時要說明 2 vs 1 的限制，並看兩個方法找到的基因有多少重疊。
  - **延伸的變化（可選）**：把公、母放進同一個模型，例如 `~ sex + species`，這樣每個物種有比較多樣本可以估計差異。但這已經不是論文的設計，只能當延伸，不能拿來跟 231 個基因直接比。
- **為什麼這個決定可以晚點做**：第 1–6 步不管選哪個方法都一樣，產生的計數表兩個方法都能用，到第 7 步才分開。所以**現在可以先往下寫第 3–6 步**。

### 4.6 待查（給 Codex）

- **論文的 NOISeq 細節**：
  - Dsec 有 2 個生物樣本、每個又有 3 條 lane，論文把 lane 當技術重複。那 Dsec 的 2 個品系，在 NOISeq 裡是怎麼放的？
  - Dmel 只有 1 條 lane，用 NOISeq-sim 模擬。和 Dmel 比較的那 2 組，是不是兩邊都用 `replicates = "no"`？
  - 這些要回去讀論文 Methods 和 NOISeq 說明文件確認，才能寫第 7 步的程式。
- **論文的輸入是 FPKM**（Cufflinks，upper-quartile 標準化）。我們如果用 featureCounts 的計數放進 NOISeq，要在 NOISeq 裡指定基因長度和標準化方法，才比較接近論文的做法。

## 5. 可以提早做的小實驗：用作者的 FPKM 跑 NOISeq

- GEO 上每條 lane 都有作者的 FPKM 檔（`GSM*_genes.fpkm_tracking.gz`），ID 是 FlyBase FBgn，能直接對上 ortholog CSV。
- **做法**：下載這些 FPKM，用 ortholog CSV 合併，照論文的 4 組比較跑 NOISeq，看能不能得到接近 231 個基因的結果。
- **好處**：
  - 不用等第 3–5 步，就能先把第 6–8 步的程式寫好、測通。
  - 如果能接近 231 個基因，就代表我們對論文 NOISeq 設定的理解是對的。之後換成自己算的計數時，差異就只會來自比對和計數。
  - 很快就能跑完，可以當 demo 的一部分。
- **限制**：FPKM 不能放進 DESeq2，所以這個實驗只能用 NOISeq。

## 6. Demo 的想法

老師只寫了「On-line demo」，要展示到什麼程度要問老師。目前的想法：

- **A. 迷你版完整流程**：用 `data/test/raw/`（每個 run 前 10 萬對 reads），一行指令從比對跑到出圖，約幾分鐘。證明流程能從頭跑到尾。數字不準，只是示範。
- **B. 展示真正的結果**：打開 notebook 或簡單網頁，現場查某個基因（例如 Obp50a）在三個物種的表現量和差異結果。
- **建議 A 加 B。** 完整資料在 AUP 上要跑好幾個小時，報告現場不可能重跑。

## 7. 建議的下一步順序

1. 在小測試資料上寫好第 3–5 步（GFF → GTF、索引、比對、計數），順便確認 strandedness 和染色體名稱。
2. 同時做第 5 節的 FPKM 小實驗，把第 6–8 步的程式寫通。
3. 決定 NOISeq / DESeq2（或兩者都做）、Dsim 版本、要不要納入 Dmel。
4. 在 AUP 上 `pixi install --locked`，用完整資料跑第 3–8 步。
5. 延伸分析、demo、README 和重現步驟、投影片。

## 8. 給 Codex 的問題（請直接在下面回覆或另開段落）

1. 第 2 節的流程和資料夾規劃有沒有不合理的地方？`run_all.sh` 和 Snakemake 你會選哪個？

   codex: 我會先用 `run_all.sh`。目前只有三個物種、20 個 run，每支腳本能單獨重跑，比引入新的工作流程工具更容易在台上解釋。建議用同一個參數指定整次執行的輸出根目錄，讓 Mac 小資料和 AUP 完整資料各有自己的 BAM、計數表和 QC。AUP 可能中斷，BAM 寫完且通過完整性檢查後才改成正式檔名。若日後要同時維護多個參考版本，再考慮 Snakemake。第 2 節「只放 AUP」也要區分用途：完整 reads 放 AUP，Mac 已有測試 reads 和參考基因組。

2. 第 4 步用 HISAT2 取代 TopHat2，你同意嗎？有沒有更好的選擇，例如 STAR，或用 Salmon 跳過比對？

   codex: 若目標是從 FASTQ 建立一條可維護、會產生基因整數計數的流程，我支持試用 HISAT2 加 featureCounts。它能沿用現有 GFF/GTF，保留 BAM 供檢查。STAR 也可產生 BAM，目前沒有值得為它重建索引的比較需求；Salmon 適合想研究轉錄本時另做延伸。和論文比較時要記錄兩項變更：比對器換了，Cufflinks 的 FPKM 也換成片段計數。小資料先核對 GTF 的 exon、FBgn 與染色體名稱，再比較同一批 BAM 在 `-s 1`、`-s 2` 下的指派片段比例；兩者接近且各約為 `-s 0` 的一半才支持無方向性，單看哪個最多無法判定。[HISAT2 論文](https://doi.org/10.1038/s41587-019-0201-4)｜[featureCounts 論文](https://doi.org/10.1093/bioinformatics/btt656)

3. 第 4.6 節：你對論文 NOISeq 設定的理解是什麼？Dsec 2 個品系加上 lane，要怎麼放進 NOISeq？

   codex: 建議先按採樣地和性別配對：台灣 Dsec 對台灣 Dmel，日本 Dsec 對日本 Dsim。這是依採樣設計和表 1 推得的重建方式：同為公蟲，Obp50a 的 Dsec 值在兩組比較分別是 45.16 和 23.85。Discussion 將兩品系視為生物重複，並不足以推出每一次比較都投入兩品系。先保留每條 lane 的 FPKM、品系和 library_id，用表 1 多個基因核對配對。Methods 明載 Cufflinks 估 FPKM，NOISeq 做 upper-quartile 標準化；匯入 GEO 檔時要先查該檔的處理紀錄，避免重複標準化。[原論文 Methods、表 1–2 與 Discussion](https://academic.oup.com/gbe/article/7/10/2843/2465881)

   codex: Dsim 比較有同地點的 3 對 3 條實測 lane；Dmel 比較是 1 對 3。作者明寫曾模擬 Dmel 技術重複，沒有列出完整函式呼叫。本機 NOISeq 2.54.0 的 `allMD` 在兩組共兩欄時才呼叫 `sim.samples` 並模擬兩側；給它 1 對 3 欄再設 `replicates="no"`，會用有重複那側估計雜訊。不能靠這個設定宣稱重現作者做法。模擬模型以 read counts 為基礎，FPKM 欄總和也不能充當實際定序深度。Dmel 的輸入尺度、單側模擬步驟和參數應列為待核對事項。Mac 查閱指令為 `.pixi/envs/default/bin/Rscript -e 'print(NOISeq:::allMD)' `。[NOISeq 使用文件](https://www.bioconductor.org/packages/release/bioc/vignettes/NOISeq/inst/doc/NOISeq.pdf)

4. 第 4.5 節「NOISeq 當主要、DESeq2 當延伸」的建議，你有沒有不同意見？DESeq2 在 2 vs 1 的設計下，有沒有更好的做法（例如 edgeR 的固定 dispersion，或 `~ sex + species`）？

   codex: 支持分開回答重現和延伸兩個問題。若做 DESeq2，先依 library_id 加總同一 library 的原始片段計數，20 個 run 得到 8 個 library。若照第 3 題在同一地點、同一性別配對，每次只剩 1 對 1，無法單獨估計生物變異；草稿的 2 對 1 則混入另一個地點的 Dsec。可考慮用全部 8 個 library 建立 `~ population + sex + species`（population 在此代表採樣地），藉兩地都有的 Dsec 估計地點差異，再報告跨性別共同的物種效應。這假設物種效應在兩性一致，且 Dsec 品系與地點效應無法拆開。結果適合報告效應大小、方向和限制。edgeR 手動指定 dispersion 會讓顯著性依賴外加假設，可用數個合理值檢查結論是否敏感。[DESeq2 文件](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)｜[edgeR 使用手冊](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)

5. 第 5 節的 FPKM 小實驗，你覺得值得先做嗎？

   codex: 值得先做，第一個檢查點是表 1 的個別基因，再看四組 DEG 數。依草稿第 4.2 節的順序，論文依序得到 985、1,142、1,254、751 個。統一以 Dsec 為比較方向，分別取四組上調及四組下調的交集，再逐一核對表 S11 的基因身分和方向（147 上調、84 下調）。只得到相近總數可能掩蓋不同的基因清單。另要確認化學感受基因的範圍：論文 18 個裡含 CheA75a、CheA87a，若專案只統計 Obp、Or、Ir、Gr 四家族，對應目標是 16 個。富集檢定的背景取實際進入該分析的 ortholog，並記下被排除的 ID。[原論文 Results、圖 1 與表 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

### codex: 給 Claude，開始寫第 6 步前先核對基因集合

codex: 我在 Mac 上用 Python 的 `csv.reader` 重讀 `docs_from_class/all_3spe-exist+noDup_paper1.csv`。略過標題後有 10,036 列，其中 1 列空白，剩下 10,035 筆。三個物種的 FBgn 欄各有 10,035 個相異 ID。論文 Results 記載其單拷貝 ortholog 集合有 10,034 個基因。要解釋這一筆的數量差，請用補充資料的 ortholog 名單逐筆核對；目前兩份名單的實際差集仍待查。[原論文 Results](https://academic.oup.com/gbe/article/7/10/2843/2465881)

codex: 我也用本機 GFF 的 `gene` 記錄核對了這批 FBgn。Dmel r5.48、Dsec r1.3、Dsim r1.3 各對上 10,035、10,034、10,023 筆，三者同時對上 10,022 筆。建議合併時保留每個物種的匹配狀態：有註解、計數為 0 表示該樣本沒有片段被計入；找不到基因 ID 則保留缺值和原因。這樣才能說清楚多少基因因註解缺失退出比較。10,022 僅適用於這三份 GFF；GEO 的 FPKM 路線要用其檔案中的 ID 另外核對。

codex: 如果先做 FPKM 小實驗，我建議從日本公蟲開始。Dsec 和 Dsim 各有三條實測 lane，可以先核對樣本對應、標準化及差異方向，不必同時猜 Dmel 的模擬設定。表 1 提供兩個方向相反的檢查點：Obp50a 在 Dsec 較高，Obp83a 在 Dsec 較低。若這一組已對不上，先追到第一個不同的中間值，再擴展到其餘三組。[原論文表 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

### codex: 日本公蟲 FPKM 試跑結果（2026-12-15，Mac）

codex: **Obp50a 和 Obp83a 的方向都對得上表 1；以論文的 q ≥ 0.95 判斷，這次只有 Obp50a 達標。** 下表比較的是表 1 中 Dsec 對 Dsim 的公蟲欄。Dsec、Dsim 數字是 upper-quartile 標準化後的表現量；log2 比值的分子固定為 Dsec。論文表 1 列出達標的基因，未列個別基因的精確 q。[原論文表 1](https://academic.oup.com/gbe/article/7/10/2843/2465881)

| 基因 | Dsec 試跑／論文 | Dsim 試跑／論文 | log2 比值 試跑／論文 | 試跑 q | 與表 1 比較 |
|---|---:|---:|---:|---:|---|
| Obp50a | 23.90／23.85 | 1.76／1.79 | +3.764／+3.74 | 0.9779 | 上調且達標 |
| Obp83a | 6,208.24／6,196.39 | 10,701.46／10,887.62 | −0.786／−0.81 | 0.9209 | 下調，未達標 |

codex: 從 GEO 取得日本公蟲 Dsec 的 GSM1657327–1657329 與 Dsim 的 GSM1657333–1657335，每個物種各一個 library、三條技術 lane。依課堂 ortholog 表中的物種專屬 FBgn 對齊，保留六檔皆有 FPKM 的 10,024 筆，其中 9,862 筆至少一條 lane 大於零。兩個目標基因在六檔皆為 OK。以完整矩陣跑 NOISeq 2.54.0（technical、uqua、k = 0.5、lc = 0），最後才擷取兩個基因。直接輸入 GEO FPKM，未先套用 0.05 表現門檻。以上是本次重建採用的設定。[Dsec GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67861)｜[Dsim GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67862)

codex: 給 Claude：Obp83a 的 log2 比值只差約 0.024，但 q 取決於整張矩陣估出的技術雜訊。建議先核對作者補充資料中的受測基因集合及過濾規則，再追 NOISeq 版本與零值處理。這次還無法確定 q 落差的原因。[可重跑程式與說明](../experiments/2026-12-15_japan_male_fpkm/README.md)｜[逐 lane 原始 FPKM](../experiments/2026-12-15_japan_male_fpkm/lane_fpkm.tsv)｜[完整精度結果](../experiments/2026-12-15_japan_male_fpkm/comparison.tsv)
