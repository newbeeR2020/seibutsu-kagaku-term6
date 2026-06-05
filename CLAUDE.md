# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## このディレクトリの性質

ソフトウェアプロジェクトではなく、**生物化学基礎実験 ターム6**(リゾチーム濁度アッセイ)の
データ解析一式。R スクリプトで Excel の実験データをフィットし、結果の表・図を Word レポート
(`生物化学実験六週目レポート11班安孫子リク2026年5月.docx`)に書き込むのが目的。
git のルートはホームディレクトリ(`/Users/rickabiko`)なので、このディレクトリ単位でコミット範囲を
意識すること。

## 実行方法

すべて R スクリプト。単独で `source()` または `Rscript` で実行する想定:

```bash
Rscript 標準試料解析四日目_残差ランズ検定.R
```

- 依存パッケージ: `readxl`, `tidyverse`, `broom`, `officer`, `flextable`(長時間解析は `minpack.lm`)。
- スクリプトによっては冒頭に `install.packages(...)` がベタ書きされている(例: `標準試料解析四日目_ナイーブ.R`)。再実行時はコメントアウトしてよい。
- 入出力パスは**絶対パスでハードコード**されている(`/Users/rickabiko/授業/生物化学基礎実験/ターム6/...`)。環境が変われば全スクリプトのパス修正が必要。

## 共通の解析パイプライン(標準/試料スクリプト)

`標準試料解析*.R` と `試料1-4解析*.R` はほぼ同じ骨格:

1. `read_excel()` で `.xlsx` 読み込み → 1列目を `time` にリネーム
2. `pivot_longer()` で濃度ごとの long 形式に
3. 濃度ごとに `nls(A ~ SSasymp(time, Asym, R0, lrc))` で**指数減衰フィット**
   - `SSasymp`: `A(t) = Asym + (R0 - Asym) * exp(-exp(lrc) * t)`
   - 速度定数 `k = exp(lrc)`、SE はデルタ法 `se_k = k * std.error`
   - 初速度 `v0 = k * (R0 - Asym)`(`v0_per_min = v0 * 60`)
4. ggplot でフィット曲線・残差プロット
5. `flextable` を `read_docx()` した既存レポートに `body_add_flextable()` で追記し上書き保存

**注意**: 手順5は冪等でない。同じスクリプトを2回流すとレポート `.docx` に表が二重に追記される。
レポートを触る前に内容を確認すること。

## ファイル命名規則 — サフィックスが「カットオフ決定戦略」を表す

同じデータに対し、指数フィットの**フィット範囲(t_max_fit)の決め方**だけが異なる派生版が並んでいる:

- `_ナイーブ` … カットオフなし。全データ点をそのままフィット
- `_手動カットオフ` … `cutoff_tbl` に濃度ごとの `t_max_fit` を手で指定
- `_残差ランズ検定` … Wald–Wolfowitz ランズ検定で残差の系統的湾曲(lack-of-fit)開始点を検出し、その直前を自動採用(`ALPHA`, `MIN_PTS` で制御)
- `_オリジナルヒューリスティクス` … 独自ルールで自動カットオフ
- `_fixed_Asym` … `Asym` を固定したフィット

`一日目 / 二日目 / 四日目` は実験日(データセット)の違い。`標準試料*` は標準リゾチーム、
`試料1-4*` は未知試料の解析。新しい戦略を試すときは、いずれかの既存版をコピーして
カットオフ決定部分(`choose_cutoff()` まわり)だけ差し替えるのが流儀。

## 長時間 OD600 解析(`files/`)

`files/lysozyme_OD600_analysis.R` は別系統。`標準試料_長時間.xlsx` の長時間 OD600 減衰を
**単一指数 / 二相指数 / 伸長指数(KWW)** で `nlsLM`(Levenberg–Marquardt)フィットし AIC 比較、
実効速度定数 `k_eff(t) = -dln(OD)/dt` を算出して `lysozyme_longtime_analysis_R.png` に4面プロット出力。
考察は `files/考察2_OD600モデル.md` / `.tex` / `.docx` に対応。

## データファイル

- `標準リゾチーム活性*.xlsx` … 標準リゾチームの吸光度時系列(列=濃度)。`3` が最新で多くのスクリプトの入力
- `試料リゾチーム活性*.xlsx`, `試料3.xlsx` … 未知試料データ
- `標準試料_長時間.xlsx` … 長時間 OD600(列構成が `[秒, 0.4mg/mL, 空, 秒, 0.8mg/mL]` で列名重複 → 位置で読む)
- `~$...xlsx` は Excel のロックファイル。編集・コミット対象外
