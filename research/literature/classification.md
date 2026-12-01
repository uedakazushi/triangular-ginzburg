# 三角箙の数値的存在問題・PBW 境界に関する先行研究監査

一次資料確認日：2026-12-02（日本時間）。対象原稿：現行 `papers/sections/numerical_geometry.tex`。
本資料は文献と主張の比較を現在の状態に整理したものであり、検索ログではない。

## 結論

**Markov 型の多項式増大分類は既知である。他方、全ポテンシャルについての `(3,3,4)` 非存在と、任意の基底・項順序を許した二次 Gröbner 基底による存在範囲の完全判定が、本稿の中心となる新規性候補である。** 確認した一次資料から、これら二つを既存の定理に還元することはできなかった。ただし、文献検索で一致を発見しなかったことは、未発表結果を含む全世界的な優先性の証明ではない。

対象は標数0の代数閉体上の有向三角箙、斉次三次ポテンシャル、正則性 `H^{<0}(Γ)=0` である。多項式増大は仮定しない。ここでいう「三頂点」は、自由代数上の「三生成元」とは異なる。また、二次 Gröbner 基底を持つという PBW 性と、フィルター代数の PBW deformation とも区別する。

## 1. 直接の先行研究と適用範囲

### Bocklandt：一般理論、巡回箙、正値性の見通し

Raf Bocklandt, *Graded Calabi Yau algebras of dimension 3*, Journal of Pure and Applied Algebra **212** (2008), 14–32. 本文確認版： [arXiv:math/0603558v1](https://arxiv.org/pdf/math/0603558)。頁はこの19頁のPDFに従う。

| 参照箇所 | 確認した内容 | 本稿との関係 |
|---|---|---|
| Theorem 4.3、Corollary 4.4、p.10 | 標準 potential 複体の完全性による判定、良いポテンシャルの可算個の開条件 | 基礎理論。very general という結論自体は新しくない。 |
| Theorem 4.6、pp.10–11 | 行列 Hilbert 公式および係数非負条件 I1–I3 | 本稿の出発点。公式自体を新結果としない。 |
| Lemma 5.1、p.12 | 特定の先頭項・重なり・未使用末尾を使う十分条件 | 本稿の構成方法はこれを使う。必要条件や三角箙の数値的最適範囲は述べていない。 |
| Lemma 5.2、p.13 | 一頂点に多数のループを持つ例 | 等生成三角箙への周期被覆による適用には既知例との重複がある。 |
| Theorem 5.5、p.14 | `k` 頂点、各辺2本以上、次数 `d=ℓk`、**ℓ≥2** | 三頂点の**三次**の場合は `ℓ=1` なので適用外。ここを取り違えない。 |
| Remark 5.6、p.14 | `ℓ=1` は別問題。末尾で I1–I3 の十分性を計算に基づいて予想するが、証明はないと明記 | `(3,3,4)` の結果は、この未証明の見通しへの反例候補。証明済み定理を否定するものではない。 |

雑誌版の同じ箇所の全文を今回取得できなかったため、Remark 5.6 の具体的な文章は上の arXiv 版で確認したものとする。

### Gaddis–Rogalski：Markov 型については完全に重なる

Jason Gaddis and Daniel Rogalski, *Quivers supporting twisted Calabi–Yau algebras*, Journal of Pure and Applied Algebra **225** (2021), no.9, 106645. [DOI](https://doi.org/10.1016/j.jpaa.2020.106645)、[arXiv:1809.10222v2](https://arxiv.org/pdf/1809.10222)。

**Proposition 2.4、PDF p.12** は、有向三角箙の正の矢印数 `(a,b,c)` について、斉次三次ポテンシャルにより Calabi–Yau かつ GK 次元3の代数が存在する条件を、まさに

$$
a^2+b^2+c^2=abc
$$

と述べる。論文全体の型分類にも多項式増大の仮定がある。本稿の Markov 型の存在・多項式増大分類は、類似結果との「整合」だけではなく、**この命題を再掲・利用した既知部分**として明示すべきである。`C<0` の指数増大領域の全存在分類は、この論文では得られない。

### Beineke–Brüstle–Hille：変異の算術

André Beineke, Thomas Brüstle and Lutz Hille, *Cluster-cyclic quivers with three vertices and the Markov equation*, Algebras and Representation Theory **14** (2011), 97–112. [arXiv:math/0612213v2](https://arxiv.org/pdf/math/0612213)。

**Theorem 1.2、PDF p.3** は cluster-cyclic 条件、Markov 定数 `C`、変異軌道の基本領域を扱う。`C≤0` における一意的 reduced representative はこの理論の範囲にある。cluster-cyclic 条件には `C=4` の族も含まれるため、**cluster-cyclic であることを正則ポテンシャルの存在と同一視できない**。正整数の `C=0` 解は、通常の Markov triple を3倍したものになる。

### Keller–Yang：正則性を変異で移す根拠

Bernhard Keller and Dong Yang, *Derived equivalences from mutations of quivers with potential*, Advances in Mathematics **226** (2011), 2118–2168. [arXiv:0906.0761](https://arxiv.org/pdf/0906.0761)。

**Theorem 6.2、PDF p.34** は、条件を満たす完備 Ginzburg 代数について、変異の前後でコホモロジーの0次集中を保存する。単なる導来同値だけからこの結論を導いてはいけない。本稿では flattening の単射性、二次項の除去後も三次であること、正の重みによる完備版と通常版の比較が追加の橋渡しになる。これらを明示すれば、数値変異 `c↦ab−c` を正則性に適用できる。

### Reyes–Rogalski：増大理論と用語の整理

Manuel L. Reyes and Daniel Rogalski, *Growth of graded twisted Calabi–Yau algebras*, Journal of Algebra **539** (2019), 201–259. [arXiv:1808.10538](https://arxiv.org/pdf/1808.10538)。**Theorem 1.3、PDF pp.4–5、Proposition 2.8、pp.9–10** に一般的な行列 Hilbert 公式と有理 Hilbert 級数からの増大判定がある。本稿の指数増大率は、この理論と三角箙での具体的な行列反転の帰結として位置付ける。

同著者, *Graded twisted Calabi–Yau algebras are generalized Artin–Schelter regular*, Nagoya Mathematical Journal **245** (2022), 100–153. [arXiv:1807.10249v2](https://arxiv.org/pdf/1807.10249)。**Theorem 5.15、PDF p.42** は、局所有限次数付き代数の twisted CY 性と generalized AS-regular 性・半単純商の分離性の対応を与える。次数0が `k³` の本稿では分離性が満たされる。有限 GK 次元を含む古典的 AS-regular の定義と混同しない。

書誌事項は [Rogalski の研究一覧](https://mathweb.ucsd.edu/~drogalsk/research.html) でも照合した。

## 2. 後続研究・近接分類との照合

| 文献 | 一次資料で確認した範囲 | 本稿との切り分け |
|---|---|---|
| Gaddis–Lamkin–Nguyen–Wright, *Four-vertex quivers supporting twisted graded Calabi–Yau algebras*, Linear Algebra Appl. 689 (2024), 86–107; [arXiv:2305.06418](https://arxiv.org/pdf/2305.06418), Theorem 1、p.2 | 大域次元3、GK次元3、四頂点、指定された Nakayama 置換 | 増大仮定なしの三角箙の分類ではない。 |
| Iyudu–Shkarin, *Potential algebras with few generators*, Glasgow Math. J. 62 (2020), S28–S76; [arXiv:1806.06829](https://arxiv.org/pdf/1806.06829)、pp.1–2 | 自由代数、すなわち一頂点ループ箙上の少数生成元の potential algebra | 三頂点・`a+b+c` 本の矢印からなる本稿の分類とは対象が違う。 |
| 同著者, *Classification of quadratic and cubic PBW algebras on three generators*; [arXiv:1806.06844](https://arxiv.org/pdf/1806.06844)、pp.1–2 | 三生成元の特定の多項式 Hilbert 級数を持つ代数の分類。PBW の二つの用語を区別 | 任意基底・項順序という PBW の定義は共通だが、三角箙の数値境界は対象外。 |
| 同著者, *Three dimensional Sklyanin algebras and Gröbner bases*; [arXiv:1601.00564](https://arxiv.org/pdf/1601.00564)、pp.1–2 | Sklyanin および一般化 Sklyanin の三生成元表示 | 非PBWの Koszul 代数は既知の現象。本稿で新しいとするなら三角箙の型・変異軌道に関する最適性である。 |
| Gaddis–Zazycki, *Dimension two twisted graded Calabi–Yau algebras on two-vertex quivers*; [arXiv:2508.01950](https://arxiv.org/abs/2508.01950) | 要旨と対象確認：二次元・二頂点 | 本稿の三次元・三頂点の分類を解決しない。 |
| Gaddis–Keeler, *Quiver down-up algebras of type A*; [arXiv:2512.02821v2](https://arxiv.org/abs/2512.02821) | 要旨と対象確認：拡大 A 型の double に由来する quiver down-up algebra | 有向三角箙の一般の三重テンソルとは異なる。 |

[Gaddis の現行研究一覧](https://www.ncalgebra.org/research.html) も確認した。四頂点の後続研究および学生研究の説明には有限 GK 次元という仮定が引き続き現れる。

検索では「Ginzburg regular」「三角／cyclic quiver」「three vertices」「3,3,4」「quadratic Gröbner」「Bocklandt Remark 5.6」「good superpotentials」「exponential growth」などを組み合わせ、両検索系で確認した。検索結果には Jacobi-finiteness、曲面の triangulation、三生成元の connected algebra が多く含まれる。これらを本稿の正則性の存在判定と混同しない。

なお、`arXiv:2609.11200` の *Obstructions to Jacobi-Finiteness of Quivers with Potentials* という2026年の近接研究が索引に現れたが、今回本文を取得できなかった。この研究の内容を確認済み定理として使用していない。Jacobi 代数の有限次元性と本稿の正則性は別の条件である。

## 3. 主張別の新規性評価

| 現行の主張 | 評価 | 理由・原稿上の扱い |
|---|---|---|
| 標準複体、Hilbert 行列、very general 性 | 既知の一般理論 | Bocklandt を明示する。通常版／完備版の説明を補う価値はある。 |
| `C` の変異不変性、一意的 reduced representative | 既知 | BBH の範囲。正則性との橋渡しは KY を正確に適用する。 |
| `C=0` の全ての型で存在、GKdim3 | **既知の正確な重複** | GR Proposition 2.4。中心的な新結果に数えない。 |
| 正則なら `C≤0`、具体的指数増大率 | 一般理論の三角箙への数値的帰結 | 必要条件の整理として有用。単独の大きな新規性の根拠にはしない。 |
| 全ての `(3,3,4)` テンソルに `dim(A_W)_{5,02}≥30`、`dim H⁻¹(Γ)_{5,02}≥1` | **有力な新規性候補** | 全ポテンシャルに対する非存在。正値性の未証明の期待を否定する具体例。主要論証を読んで矛盾を見いださなかった。 |
| `(3,3,4)` は I1–I3 を全係数で満たす | 上の非存在と組で有力 | 有限次数の実験だけではなく、係数漸化式による全次数の証明がある。 |
| 二次 Gröbner 基底で実現可能 iff `3≤a≤b≤c≤(a−2)(b−2)+2` | **有力な新規性候補** | 十分性の一般道具は既知。任意の基底・admissible order に対する必要性、全域を埋める構成、変異軌道の境界に追加内容がある。 |
| reduced `a≥6` で存在 | PBW 境界の直接の系 | 独立の新しい現象として数えず、正確な仮定とともに伝える。 |
| 格子三つ組の gcd／2進条件 | **既知** | 別担当の一次資料監査で Öztürk 2025 と同値と確認。原始格子判定そのものの新規性は撤回する。 |
| 正値錐と指定曲線上の helix、通常 Ginzburg への移行 | 別途比較すべき追加部分 | 格子判定の既知性と分離して扱う。楕円構成監査を参照。 |

### 「a が十分大きければ」の正確な意味

必要なのは reduced representative

$$
3\le a\le b\le c,\qquad 2c\le ab
$$

に移した上での `a≥6` である。このとき

$$
c\le ab/2\le(a-2)(b-2)+2
$$

なので PBW 構成が適用できる。昇順という仮定だけでは成立しない。例えば `(6,6,100)` は `C=6472>0` で存在しない。さらに `C≤0` を加えても reduced 条件を省くことはできず、`(9,33,293)` は `C=−2` の非存在軌道に属する。

### 未解決範囲

PBW 条件も楕円条件も存在の十分条件であり、その外側で直ちに非存在を意味しない。特に `(3,4,6)`, `(3,5,6)`, `(4,4,7)` などを有限重みの計算だけで決着済みにしてはならない。`c≤20` などの有限窓で得られた未判定型の個数は、全体で残る型の個数ではない。

## 4. 今回の証明点検の範囲

### `(3,3,4)` の普遍障害

現行原稿 `ng:334` の詳細な証明を点検した。次の連鎖を本文で点検した。

1. 一般の4次元部分空間 `B⊂X⊗Y` に対し、`D=(X⊗Y)/B` の双対の Segre 切断は六点である。
2. 三枚の超平面による線形正規な次数6の楕円曲線と最後の切断を用いることで、任意の五点が `P(D*)` を張る。
3. 異なる二点から、残る `YZ`・`ZX` 関係を消す `p_i⊗ζ_ij⊗p_j` が得られる。
4. 一般の `B` に階数1の行列がないことから `ζ_ij` と `ζ_ji` は比例せず、六点の frame 表示で30個の独立性を示せる。
5. 関係行列の階数の半連続性により、一般点の下界は全テンソルへ拡張される。
6. 重み5の複体の Euler 特性29と左端単射性から `H⁻¹≠0` が従う。

この証明は単一テンソルの階数計算に非存在を依存していない。一般点の次元がちょうど30、負コホモロジーがちょうど1という強い等式には、明示テンソルの有理数階数証明書を使う。

本文には、六点の線形一般位置、商 `(D⊗Z⊗D)/(L⊗D+D⊗R)` と `L,R` の定義、30個の独立性の詳細を収録している。

### 数値的正値性

記号計算で、一般の `a,b,c` に対する行列式因数分解と、`(3,3,4)` での `H`、I2、I3 の三つの分子行列を独立に再計算し、原稿の表示との一致を確認した。全次数の非負性は `d_n≥3d_{n−1}` と各二次分子の係数評価による本文の証明を点検した。これは、計算機で有限個の係数を列挙して全次数を推定したものではない。

### PBW の最適性

現行 `ng:pbw` の詳細な証明を点検した。二次初期イデアルの禁止二文字のグラフに対し、道長3の Hilbert 係数が各矢印群で重なりをちょうど一つに限定すること、純粋な始点・終点の数から上限が出ることを確認した。元の巡回微分そのものを Gröbner 基底と仮定しない点を、現行の定理文と証明に明記した。

十分性の種 `U_n`、三方向の同時拡張、矩形構成の先頭項表と重なりの列挙を読んだ。一般の全パラメータに対する形式証明器による検証は行っていない。組版と再現計算の実施範囲は [verification.md](../verification.md) に記す。

## 5. 原稿・研究方針への推奨

主原稿の中心は、**正値性では捉えられない普遍的な syzygy 障害**と、**二次 Gröbner 基底による構成の最適な数値境界**に置く。その上で、既知の Markov 分類を比較対象、楕円構成を PBW 境界を越える第二の方法として配置するのが自然である。

「正則三角箙の完全分類」として公表してはいけない。原稿には既に残る型があり、一般の係数空間での正則性判定にも別の問題がある。「全ての新規性を確定」とするより、一次資料との正確な重複を除き、新規性候補と再検証箇所を具体的に示す方が、現在の到達点を正確に表す。

