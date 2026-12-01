# 検証状態と再現手順

2026-12-02 / v1.0。日付は日本時間。
本書は現行資料について実際に確認した範囲を示す。
保存済み証明書の `PASS`、本文の証明、今回の証明読解、今回の計算、形式証明を区別する。

## 1. 数学的証明の点検

| 対象 | 今回確認したこと | 限界 |
|---|---|---|
| `(3,3,4)` の普遍障害 | Segre切断の六点、線形一般位置、商の表示、30個の双対元、半連続性、重み5のEuler特性の論証を読解 | 有理数特殊化一例の計算だけで普遍性を主張していない。形式検証ではない |
| Bocklandt I1–I3 | 行列式・分子行列を独立に記号計算。全次数非負性の漸化式による本文の論証を点検 | 有限係数の列挙から全次数へ外挿したものではない |
| PBW境界 | 任意基底・項順序を含む禁止二文字グラフの必要性、種と拡張・矩形構成の十分性を点検 | 全パラメータを形式証明器で検証していない |
| 楕円正値錐 | 固有値・錐の二次不等式・初期値の記号恒等式、原始類の構成、既知結果との接続を点検 | 非埋込み応用の全節を独立に監査したわけではない |
| Frobenius/Koszul模型・固定14型 | 積表、bar微分の符号、corner、完備化、既知代数からの被覆と非構成可能性の証明を読解 | Roos原論文全文は未確認。直接入力のMcCullough–Seceleanu Theorem 5.1を確認 |
| 正則開領域 | `op:chain`, `op:balanced-open`, `op:344`, `op:quartic` の核の鎖・colon・階数層・因数分解を点検 | 全ての明示族と巨大行列を再計算したわけではない |
| 論文III–V | 保存本文と証明書の対応、HIO・高次Koszul双対・Ulrich/外積syzygyとの重点比較、下記の有限計算を確認 | 全証明・全新規性を完全監査したとは扱わない。全冪の純性とfiltration閉包は未解決 |

詳しい一次資料と仮定は [文献比較](literature-review.md) と個別調査に記す。
`claims.csv` の95主張を保持し、原稿ファイル・ラベルの存在を確認した。
`status_date` は状態整理日であり、95証明の全てをその日に再検証したという意味ではない。
**今回Lean等による形式証明は実行していない。**

## 2. 今回再実行した計算

Python **3.12.14**、SymPy **1.14.0**、python-flint **0.9.0**。
`python3 code/verify_core.py` の全12検査が終了コード0で成功した。
計算の入力はリポジトリ内にあり、旧bundleや会話を取得する必要はない。

| 検査名 | 基礎体・方法と結果 |
|---|---|
| `numerical-identities` | 有理数係数の記号計算。Hilbert分母、Serre特性多項式、正値錐等の13恒等式 |
| `weight5-334` | 有理数上。始点0・終点2、重み5、複体次元 `(8,163,450,324)`、微分階数 `(8,155,294)`、`d²=0`、`dim H⁻¹=1`, `dim H⁰=30` |
| `classification-c20` | 整数演算。reduced代表989型、存在940、非存在1、未判定48。数値的判定規則の実装確認 |
| `frobenius-model` | 明示整数テンソルの有理数階数、Frobenius模型とKronecker条件、指定SL₂反例 |
| `negative-controls` | 素数1000003で既知の334・346障害を検出し、有限重み検査の実装を対照例で確認。これ自体から標数0の非消滅を結論しない |
| `coefficient-determinants` | 有理数係数の巡回正規化・行列式恒等式。十分条件の計算であり、残余locusの分類ではない |
| `minimal-auxiliaries-346` | 有理数行列。補助加群N,Q,G、作用・包含・商・extension、Hom/Ext、接写像の階数 |
| `first-purity-346` | 同一の明示入力で、最初の逆Serre作用の純性を支える九つのinjective–projective複体 |
| `kronecker-syzygy` | 有理数テンソルと点の一例で評価写像・kernel・traceの階数。一般点の主張は本文の開性・既約性も使う |
| `symmetric-enlargement` | 整数上の明示サイクルと双対functionalによる非境界証明書 |
| `two-factor-enlargement` | 有理数行列と自由道代数の恒等式。二因子障害とTor比較の有限証明書 |
| `two-point-enlargement` | 整数多項式環上のサイクル・非境界証明書。パラメータ特殊化の一般論は本文も使う |

全出力・実行コマンド・パッケージ版は再実行時の `build/checks/summary.json` と各結果に出る。
生成ログはGit追跡しない。証明を支える保存済み入力・証明書は `data/` と `code/*/results/` に保持する。

### 今回は再実行していない計算

重み8の大きい複体、全てのnodal/parameter-line/saturation検査、
`(3,5,6)` の補間等は保存コード・証明書を移したが、今回の全12検査には含まれない。
これらを今回の再実行成功とは報告しない。
それぞれの入力・コマンドは [コード一覧](../code/README.md) から辿れる。

### 再現コマンド

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python code/verify_core.py
```

一部だけなら、例えば

```sh
.venv/bin/python code/verify_core.py --only weight5-334 numerical-identities
```

`--jobs 1` で逐次実行できる。係数空間の個別コードの出力先は
`TRIANGULAR_CERTIFICATE_DIR` で変更可能。入力にも同じディレクトリを使う検査は
[係数空間README](../code/coefficient/README.md) の依存順に従う。

## 3. LuaLaTeX組版

LuaLaTeX・latexmk・BibTeXで五原稿と研究ノートを組版し、PDFとSyncTeXの出力を確認した。
主原稿・分割稿・文献・外部定理参照を現在のパスへ統一した。
全六文書で、未解決引用・未解決参照・欠字・overfull hbox/vboxは0。

| 文書 | 最終頁数 |
|---|---:|
| triangular-ginzburg | 20 |
| regular-locus | 35 |
| white-surface-syzygies | 14 |
| enlargement-obstructions | 12 |
| finite-purity | 9 |
| research-notes | 14 |
| 合計 | 104 |

各PDFのテキスト抽出を確認した。画像確認は、全頁の縮小一覧（引用追加前の103頁）と、
最終版の各文書の冒頭4頁・末尾3頁、数式を含む代表頁で行った。
最終追加した序論・参考文献に切れや重なりはない。全104頁の逐字校閲ではない。

今回の実行環境には一部TeX依存が不足していたため、LuaTeX/LuaTeX-jaとIPAexを作業用環境に補い、
ローカルformatとfont mapを生成して実行した。システム設定は変更していない。
リポジトリのビルド設定に作業環境固有の絶対パスは含めていない。
通常のTeX Live環境ではREADMEに記した依存を入れて次を使う。

```sh
python3 code/build_pdfs.py
```

出力は `build/`。LaTeX Workshopの設定とレシピ相当コマンドを確認した。
**VS Code UIでのクリックやSyncTeX往復操作は未実施。**
非致命的なfont feature・旧字体命令・PDFしおり用の数式除去警告は、本文の欠字や参照不良と区別する。

## 4. 保存と再開の確認

研究方針・AGENTS・README・日本語原稿五稿・研究ノート・文献・計算資産をこのrepo内へ統合した。
旧ZIP、重複旧稿、外部文献PDF、組版中間物を研究の正本として持ち込んでいない。
主原稿は `papers/triangular-ginzburg.tex` であり、索引だけのファイルではない。
通常のGitコミットによりmainを正本として管理する。
GitHubへの保存結果とhub更新は、実際に確認したコミットを別々に報告する。
