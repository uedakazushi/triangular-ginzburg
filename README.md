# triangular-ginzburg

**三頂点の有向三角箙の三次ポテンシャル：Ginzburg 正則性の存在条件、係数空間、syzygy 障害。**

2026-12-02 / v1.0。研究の正本はこのリポジトリの `main`。
再開時は **[研究方針](00_research_plan.md)** を最初に読み、[AGENTS.md](AGENTS.md) に従う。
研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 現在の問いと到達点

標数0の代数閉体上で
$0\xrightarrow{a}1\xrightarrow{b}2\xrightarrow{c}0$
の三次ポテンシャル $W$ を考える。
Ginzburg 正則性は $H^j(\Gamma_W)=0\ (j<0)$ と定義し、増大条件を含めない。
$C=a^2+b^2+c^2-abc$ とおく。

| 内容 | 現在の位置づけ |
|---|---|
| 正則なら $C\le0$。正則代数が多項式増大となる型は $C=0$ | 行列 Hilbert 級数の一般理論と、Gaddis–Rogalski Proposition 2.4 の既知分類を利用 |
| $(3,3,4)$ の全ポテンシャルは非正則。重み5に一様な障害がある | 本文に証明あり。主要な幾何学的論証を今回点検。有力な新規性候補 |
| 二次 Gröbner 基底による正則例の存在範囲は $3\le a\le b\le c\le(a-2)(b-2)+2$ | 任意基底・項順序を含む必要性と構成の証明あり。有力な新規性候補 |
| reduced 代表 $3\le a\le b\le c,\ 2c\le ab$ で $a\ge6$ なら存在 | 上の PBW 定理の系。昇順だけでは成立しない |
| 楕円 helix による存在条件と全方向の正値錐 | 格子の gcd・2進条件は Öztürk の既知結果。正値錐と指定矢印数への幾何的適用を新規性候補として比較 |
| 有限 Frobenius 模型、係数空間の開条件、有限検査の限界 | Koszul 双対の一般機構と非構成可能性の一般現象は既知。三角テンソルでの具体化・開領域の定理を区別 |
| $(3,4,6),(3,5,6),(4,4,7)$ など | 正則例の存在は未解決。有限重みの消滅を全次数へ延ばしていない |

既知部分・本研究で加えた部分・未確認点は **[先行研究と新規性](research/literature-review.md)**、
検証の実施範囲は **[検証と再現](research/verification.md)** に記す。
文献検索で一致を見つけなかったことを優先性の確定とは扱わない。

## 原稿とノート

原稿はすべて日本語 LuaLaTeX。五つの原稿区分を保持しているが、五本の投稿論文として確定したものではない。

| 区分 | 本文のある主ファイル | 役割 |
|---|---|---|
| I・主原稿 | [papers/triangular-ginzburg.tex](papers/triangular-ginzburg.tex) | 数値的存在問題、334障害、PBW境界、楕円helix |
| II | [papers/regular-locus.tex](papers/regular-locus.tex) | 正則係数空間、Koszul filtration、開条件と有限判定の限界 |
| III | [papers/white-surface-syzygies.tex](papers/white-surface-syzygies.tex) | 既知のWhite曲面上での零化イデアルと線形syzygy |
| IV | [papers/enlargement-obstructions.tex](papers/enlargement-obstructions.tex) | 同時拡大、入射条件、導来tensorによる障害 |
| V | [papers/finite-purity.tex](papers/finite-purity.tex) | 逆Serre冪の純性と有限補助加群族。全冪の閉包は未完成 |
| ノート | [papers/research-notes.tex](papers/research-notes.tex) | 現在有効な入力、反例、未完成の写像、次の着手点 |

証明の所在の索引は [research/claims.csv](research/claims.csv)。
主要論文I・IIの監査と、III–Vの個別計算の確認を、全稿の完全検証と混同しない。

## 組版

TeX Live の LuaLaTeX、LuaTeX-ja、IPAex フォント、latexmk、BibTeX が必要。
リポジトリ直下で実行する。

```sh
python3 code/build_pdfs.py
```

五原稿を順に組版してから、それらを外部参照する研究ノートを組版する。
主原稿だけなら `python3 code/build_pdfs.py triangular-ginzburg`。
`latexmk` も全六文書を対象とする。
PDF・SyncTeX・中間物は `build/` に出力し、Gitでは追跡しない。
VS Code の LaTeX Workshop 設定を同梱する。

## 計算

Python 3、SymPy、python-flint を使う。分離環境で依存を入れる例：

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python code/verify_core.py
```

主要な再現計算の出力は `build/checks/`。保存された証明書は `data/` と一部の `code/*/results/` にある。
[コードの入口](code/README.md) と [検証文書](research/verification.md) に、入力・基礎体・各検査の限界を記す。
証明を支えるテンソルや証明書を保持し、大量の生成物や作業ログは収録しない。

## 次の着手

第一優先は、主原稿の334障害とPBW境界を公表可能な中心結果としてさらに精査すること。
存在問題では $(3,4,6)$ の有限補助加群族の閉包、または閉包を妨げる写像条件を決める。
有限次数の計算を増やすだけでは、全次数の正則性の証明にはならない。
