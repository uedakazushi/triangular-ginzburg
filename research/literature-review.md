# 先行研究との比較と新規性の評価

2026-12-03 / v2.0。一次資料の照合日：2026-12-02。対象は有向三角箙の三次ポテンシャルであり、
一頂点の三生成元代数、Jacobi有限性、有限GK次元だけを仮定した分類とは区別する。
本書は現在の比較結果をまとめる。詳細な定理番号・頁・証明点検は
[数値分類・PBW](literature/classification.md)、[楕円helix](literature/helix.md)、
[Koszul性・係数空間](literature/koszul.md)、[White曲面のsyzygy](literature/syzygy.md)、
[拡大障害・有限純性](literature/auxiliary.md) を参照。
論文用書誌は [references.bib](../papers/references.bib) に集約する。

## 1. 結論と研究の中心

**Markov型の多項式増大分類、原始格子三つ組の算術判定、Koszul locusの非構成可能性という一般現象は既知である。**
この三点を本研究の独立した新発見として扱わない。
博士論文は存在分類予想 `conj:existence-classification`（正則例の存在 iff $C\le0$, $C\ne-2$）を中心に構成する。
この予想の十分性は未証明であり、その先取性を確定したものではない。証明のある中核の新規性候補は次の三点である。

1. 全ての `(3,3,4)` ポテンシャルに対する普遍的な重み5のsyzygy障害。
   BocklandtのI1–I3の全次数正値性と組み合わせ、その十分性という未証明の期待を否定する。
2. 任意の矢印基底・admissible項順序を許した、二次Gröbner基底を持つ正則例の正確な数値的範囲。
3. 三周期の全方向の正値錐と、既知格子条件を指定矢印数の楕円helixの必要十分条件へ移す部分。

第7章の係数空間では、双方向核の鎖・colon閉包・階数層を使う正則開集合と具体的な次元評価が比較すべき追加部分である。
複素数上の固定 `(14,14,14)` の明示直線や有限検査の限界は、既知の非Koszul例を三角Ginzburg問題へ移す具体的帰結として位置づける。

一次資料の該当定理と照合して直接の重複を除いたが、未発表結果を含む絶対的な優先性までは証明できない。
下表の「新規性候補」は、この調査で同じ結論の先行定理を確認しなかったという意味である。

## 2. 主張ごとの比較

| 主張 | 主要な一次資料 | 評価と追加内容 |
|---|---|---|
| 標準potential複体・行列Hilbert級数・可算個の開条件 | [Bocklandt](https://arxiv.org/pdf/math/0603558), Theorems 4.3, 4.6, Corollary 4.4 | 一般理論は既知。通常版と完備版の橋渡しを本文で明記 |
| 正の三角型でGK次元3のCYポテンシャルが存在 iff `a²+b²+c²=abc` | [Gaddis–Rogalski](https://arxiv.org/pdf/1809.10222), Proposition 2.4, PDF p.12 | **正確な重複**。多項式増大部分は既知結果として引用 |
| `C`、変異の基本領域、Markov算術 | [Beineke–Brüstle–Hille](https://arxiv.org/pdf/math/0612213), Theorem 1.2 | 算術は既知。cluster-cyclic性と正則性を同一視しない |
| 正則性の変異不変性 | [Keller–Yang](https://arxiv.org/pdf/0906.0761), Theorem 6.2 | 既知の定理を使う。単なる導来同値では不足し、flattening・三次性・完備化比較を確認 |
| 成長の判定、generalized AS-regularとの関係 | [Reyes–Rogalski 2019](https://arxiv.org/pdf/1808.10538), Theorem 1.3, Proposition 2.8; [同2022](https://arxiv.org/pdf/1807.10249), Theorem 5.15 | 一般理論は既知。有限GK次元を含むASの規約と区別 |
| `(3,3,4)` 全係数の重み5障害 | 主原稿 `ng:334`。Bocklandt Remark 5.6 と比較 | **有力な新規性候補**。数値的正値性条件を満たす普遍非存在型 |
| PBW存在 iff `3≤a≤b≤c≤(a−2)(b−2)+2` | Bocklandt Lemma 5.1; 主原稿 `ng:pbw` | 十分性の道具は既知。任意基底・項順序を含む必要性と数値的最適性が**有力な新規性候補** |
| 原始整数ベクトル三つの行列式のgcd・2進条件 | [Öztürk 2025](https://arxiv.org/pdf/2508.16323v1), Proposition 2.3(i), Corollary 2.4, p.9 | **既知判定と同値**。格子補題・二周期への書換えに独立の新規性を主張しない |
| 三周期数値構造・楕円helix・Markov増大 | [Chan–Nyman 2026v2](https://arxiv.org/pdf/2604.21900v2), Theorems 1.1–1.2, Propositions 5.3–5.7, 7.2, 10.2 | 数値構造・増大は既知。主原稿の正確な正値錐と指定型の必要十分性は**新規性候補** |
| 球面helix→AS、cutのCY completion→Ginzburg | [Okawa–Ueda](https://arxiv.org/pdf/2007.07620), Theorem 5; [Keller](https://arxiv.org/abs/0908.3499), Theorem 6.10と[著者訂正](https://webusers.imj-prg.fr/~bernhard.keller/publ/KellerCorrCYCompletion.pdf)、[2018 erratum](https://arxiv.org/pdf/1809.01126) | 既知の機構の適用。本件の純二次cutが関係生成仮定を満たすことを確認 |
| 有限Frobenius模型とKoszul双対 | Grant、Grant–Iyama、Han–Liu–Wang。詳細はKoszul調査 | 一般機構は既知。任意テンソル・符号・非完備版・内部重みを明示することに実用上の内容 |
| 任意に長い線形分解を持つ非Koszul例 | Roos 1993; [McCullough–Seceleanu](https://arxiv.org/pdf/2004.10237), Theorem 5.1 | 本質的入力は既知。固定三角型の内部重みの障害へ移す帰結 |
| Koszul locusの非構成可能性 | [Polishchuk–Positselski, Quadratic Algebras](https://doi.org/10.1090/ulect/037), Chapter 6 §6, pp.127–128 | **一般現象は既知**。固定 `(14,14,14)` の明示直線等へ範囲を限定 |
| Koszul filtrationによる開領域 | CRV 2001; [Conca 2009](https://arxiv.org/abs/0903.2397), Theorem 3.2(1) | 方法・可換三次apolarの場合は既知。一般三角テンソルの双方向条件・階数層・余次元評価が比較すべき追加部分 |
| 低次の非退化性や3-regularityだけではKoszulでない | [Dubois-Violette](https://arxiv.org/abs/math/0604279v4), §9（v4では反例を追加） | 一般現象は既知。具体的三角反例を独立の一般原理と誇張しない |
| White曲面としての決定式多様体 | [Fatighenti–Meazzini–Mongardi–Ricolfi](https://arxiv.org/pdf/2204.00437), Example 6.2, p.15 | 幾何そのものは既知。その上のテンソル依存Frobenius代数の零化イデアル・全点一様表示・評価写像を追加部分として比較 |
| White曲面の既知の線形syzygy | [Eisenbud–Schreyer](https://arxiv.org/pdf/math/0111040), Example 2.4; [Eisenbud–Fløystad–Schreyer](https://arxiv.org/pdf/math/0104203), Theorems 3.1, 3.4, 3.7 | Ulrich層・可換座標環・外積代数の既知理論と、本稿の三頂点代数上の右イデアルを区別 |
| 高次表現無限性と自明拡大の高次Koszul双対 | [Haugland–Sandøy 2026](https://doi.org/10.1007/s00209-026-04017-4), Theorem 5.2, Corollaries 5.7, 5.12 | 一般対応は既知。相対的な高次Koszul性と通常のKoszul性を区別。346の21加群・258拡張の具体構成は別の新規性候補 |
| 有限filtrationによる全反復純性の基準 | [HIO](https://arxiv.org/pdf/1205.1272), Propositions 4.9, 4.15, 4.19, Theorem 4.17; 付録B | Torとfiltration帰納による形式的十分条件。有限prefixからの全反復への飛躍はしていない |
| 同時拡大の入射障害・二核単射 | Grant–Iyama、Han–Liu–Wang、[Cheng 2017](https://doi.org/10.1007/s11464-017-0655-y)と比較 | 一般の自明拡大理論は既知。特定の拡大式の非境界サイクル・禁止領域・核単射が候補。Chengは一次抄録のみ確認し定理の直接適用はしない |
| 二次Gröbner基底からのKoszul filtration | [Berghofer–Nicklasson–Thompson–Westerbäck 2026v2](https://arxiv.org/pdf/2602.06490v2), Theorems 3.8–3.9, 4.2–4.3 | 可換な決定式環・binomial edge ideal等を扱う。非可換三角テンソルの階数層条件と直接は重複しない。v1の旧Theorem 3.7は訂正済み |

## 3. 適用範囲で誤りやすい点

### 巡回箙の既知存在定理

Bocklandt Theorem 5.5は `k` 頂点、次数 `d=ℓk`、`ℓ≥2` を扱う。
三頂点・三次の場合は `ℓ=1` なので、その定理から本研究の存在分類を結論できない。
Remark 5.6末尾のI1–I3の十分性は未証明の見通しである。
334結果を「既存の証明済み定理への反例」と表現しない。

### 多項式増大とASの用語

Gaddis–Rogalskiの分類には多項式増大の仮定がある。
本研究の主な未解決領域は指数増大側であり、その分類からは決まらない。
AS-regularの定義に有限GK次元を含める文献を、指数増大を許す一般同値の根拠として用いない。
Okawa–Uedaの別論文 *Marked Artin–Schelter surfaces of del Pezzo types* はこの点を区別して読む。

### 開条件の意味

Etingof–Ginzburgの *Noncommutative del Pezzo surfaces and Calabi–Yau algebras*, Proposition 7.3.1での開性は、
形式変形の一般ファイバーへ移す性質を述べる文脈である。
全係数空間の正則locusがZariski開であることと同一視しない。
Bocklandtの可算個の開条件、有限重みの開性、全次数の正則開集合、非構成可能性は相互に異なる主張である。

### 境界と量化

- 「`a≥6` なら存在」は reduced代表 `a≤b≤c, 2c≤ab` での系。
- 楕円条件の失敗は、楕円helixによる構成を排除する。正則ポテンシャル全体の非存在ではない。
- PBW境界外でも楕円法などによる正則例がある。
- `(14,14,14)` の遅延は内部重みの遅延である。負のコホモロジー次数の絶対値についての別命題を証明したとは扱わない。
- 有限体での非消滅から標数0の非消滅は一般には従わない。整数恒等式と最大階数による完全性の持ち上げとは方向が違う。

## 4. 調査と証明点検の範囲

一般CY理論、三頂点変異、多項式増大分類、三・四頂点の後続分類、
少数生成元のpotential/PBW/Sklyanin研究、楕円helixの二・三周期分類、
原始格子と曲線の交点数、CY completionの訂正、Koszul双対と非構成可能性、
Koszul filtration、White曲面の一次資料を横断した。
詳しい読解箇所と、要旨だけ確認した近接文献は五つの個別調査に区別して記した。
未取得の文献本文を確認済み入力に使わない。

2026-12-02の主要な証明点検は、334の六点配置・PBW必要性と構成・楕円正値錐・
有限Frobenius模型・等辺型の双方向核の鎖と階数層である。
第8章・付録A/Bについても近接する一次資料との重点比較を行い、具体的な加群・サイクルと既知の一般論を分けた。
ただし全証明、全ての幾何的非埋込み応用、全特殊化の係数判定の独立検証は未了。
新規性の評価はこの範囲で維持し、公表前にさらに対象を絞った精読を行う。
