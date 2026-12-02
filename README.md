# triangular-ginzburg

**三角箙上の正則ポテンシャルの存在問題――ホモロジー代数的・幾何学的構造**

2026-12-03 / v2.0。八章と二付録からなる日本語博士論文草稿。
研究の正本はこのリポジトリの `main`。
再開時は **[研究方針](00_research_plan.md)** を最初に読み、[AGENTS.md](AGENTS.md) に従う。
研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 主予想：正則ポテンシャルの存在分類

任意の標数0の代数閉体 $k$ と正整数 $a,b,c$ に対し、有向三角箙
$Q(a,b,c):0\xrightarrow{a}1\xrightarrow{b}2\xrightarrow{c}0$ の斉次三次ポテンシャルを考える。
Ginzburg正則性は $H^j(\Gamma_W)=0\ (j<0)$ と定め、増大条件を含めない。

$$
\boxed{\quad
\exists W\in k^a\otimes k^b\otimes k^c\text{：Ginzburg正則}
\quad\Longleftrightarrow\quad
C=a^2+b^2+c^2-abc\le0,\quad C\ne-2.
\quad}
$$

**これは未証明の主予想であり、全存在分類の達成ではない。**
正整数型では右辺は $C=0$ または $C\le-7$ と同値。
変異のreduced代表 $3\le a\le b\le c,\ 2c\le ab$ では、334以外の全型に正則例が存在するという形になる。
正確な量化と位置づけは、主原稿第1章の
[主予想1 `conj:existence-classification`](papers/sections/thesis_introduction.tex) に記す。

予想は矢印数ごとの**ある係数の存在**を述べる。全係数の正則性、全正則locusの開性、
PBWまたは楕円helixによる全例の実現は主張しない。
任意の標数0代数閉体での存在と、非可算体上のvery generalな点の存在も区別する。

## 証明のある範囲と残る問題

| 内容 | 現在の位置づけ |
|---|---|
| 正則なら $C\le0$、さらに $C=-2$ には存在しない | Hilbert公式・小型の除外・334の普遍障害と変異不変性による必要条件 |
| $C=0$ の存在・多項式増大、GK次元3 | Gaddis–Rogalski Proposition 2.4の既知分類。指数増大領域と区別 |
| 334全係数の重み5障害 | 第3章に証明。主要論証は2026-12-02に点検。有力な新規性候補 |
| PBW存在 iff $3\le a\le b\le c\le(a-2)(b-2)+2$ | 第4章に任意基底・項順序での必要性と構成。新規性候補 |
| reduced代表で最小成分 $a\ge6$ なら存在 | PBW定理の系。昇順に並べただけでは成立しない |
| 楕円helixによる存在と全方向の正値錐 | 第5章。格子のgcd・2進条件は既知。正値錐と幾何的適用を比較 |
| 有限Frobenius模型・係数空間の正則開領域 | 第6・7章。既知双対性・Koszul filtrationと具体的な追加結果を区別 |
| 固定14型での任意遅延と非構成可能性 | 複素数上、既知Roos型代数からの帰結。遅延は内部重み |
| $(3,4,6),(3,5,6),(4,4,7)$ など | 主予想は存在を予測するが、現行結果では未解決 |

reduced領域でPBW・楕円の十分条件が決着させない型は、次の族で尽くされる。

- $a=3$：$b\ge4$, $b<c\le\lfloor3b/2\rfloor$ でpairwise gcdが一致しない型。
- $a=4$：$(4,b,2b-1)$（偶数 $b\ge4$）、$(4,b,2b)$（$b\ge5$）。
- $a=5$：$(5,5,12)$、$(5,6,15)$。

分類器と計算表は証明済みの `YES / NO / OPEN` を表し、予想の導入によって `OPEN` を変更しない。
$c\le20$ の989型の内訳は存在940・非存在1・未判定48であり、無限集合の密度の主張ではない。

既知結果・本研究で加えた部分・未確認点は **[先行研究と新規性](research/literature-review.md)**、
実際の検証範囲は **[検証と再現](research/verification.md)** に記す。
博士論文草稿という構成や文献検索だけから、新規性・学位審査・公表の完了を主張しない。

## 博士論文と研究ノート

主原稿 **[papers/triangular-ginzburg.tex](papers/triangular-ginzburg.tex)** は、次の本文を一つの論文として組版する。

| 章 | 内容 | 本文ソース |
|---|---|---|
| 1 | Ginzburg正則性、AS正則性と3-Calabi–Yau代数。主予想と研究全体の位置 | [総論](papers/sections/thesis_introduction.tex)・[基礎](papers/chapters/01-foundations.tex) |
| 2 | 数値的必要条件、Markov型変異と増大度 | [第2章](papers/chapters/02-numerics.tex) |
| 3 | 334の普遍障害とSegre幾何 | [第3章](papers/chapters/03-segre-obstruction.tex) |
| 4 | PBW正則ポテンシャルの存在範囲 | [第4章](papers/chapters/04-pbw.tex) |
| 5 | 楕円helixによる正則ポテンシャルの構成 | [第5章](papers/chapters/05-elliptic-helix.tex) |
| 6 | 有限次元Frobenius代数とKoszul双対性 | [第6章](papers/chapters/06-frobenius.tex) |
| 7 | 正則係数空間の幾何と有限判定の限界 | [第7章](papers/chapters/07-regular-locus.tex) |
| 8 | White曲面、syzygyと残された存在問題 | [第8章](papers/chapters/08-syzygy.tex) |
| 付録A | 同時拡大と導来テンソルによる障害の詳しい証明 | [付録A](papers/appendices/enlargement.tex) |
| 付録B | 有限補助加群と逆Serre冪の純性の詳しい証明 | [付録B](papers/appendices/purity.tex) |

[研究ノート](papers/research-notes.tex) は具体的入力・反例・証明書・未解決の写像を保持し、博士論文の定理を参照する。
証明を分散した旧稿の重複管理は行わず、有効な内容をこの本文へ統合している。
証明の所在と確実性は [主張台帳](research/claims.csv) から辿れる。

## 組版と計算

TeX LiveのLuaLaTeX、LuaTeX-ja、IPAex、latexmk、BibTeXが必要。
リポジトリ直下で次を実行すると、博士論文と研究ノートをこの順に組版する。

```sh
python3 code/build_pdfs.py
```

主原稿だけなら `python3 code/build_pdfs.py triangular-ginzburg`。`latexmk` も二文書を対象とする。
PDF・SyncTeX・中間物は `build/` に出力し、Gitでは追跡しない。
VS CodeのLaTeX Workshop設定を同梱する。

主要計算はPython 3、SymPy、python-flintを使う。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python code/verify_core.py
```

計算出力は `build/checks/`。保存された入力・証明書は `data/` と一部の `code/*/results/` にある。
[コードの入口](code/README.md) と [検証文書](research/verification.md) に入力・基礎体・限界を記す。
保存済み証明書、今回の再実行、数学的証明、形式証明を区別する。

## 次の着手

第1章の主予想と第2章の残余族を確認し、第3〜5章の中核結果の公表精査を進める。
存在問題では第8章末・付録Bから $(3,4,6)$ の補助加群族の帰還閉性を調べる。
有限回の純性や次元ベクトルだけでなく、実際の写像・extensionと全次数への帰納機構が目標である。
