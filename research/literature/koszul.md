# 有限 Frobenius 模型・固定14型・係数幾何の先行研究監査

資料確認日: 2026-12-02（日本時間）／v1.0

## 結論

最も強く新規性を検討すべき部分は、一般三角テンソルの縮約階数層の次元から双方向の核の鎖を構成し、Koszul filtration を閉じる十分条件と、その失敗集合の余次元評価である。等辺型の `op:chain`・`op:balanced-open`、非対称型の `op:344`・`op:quartic` の現行証明を今回逐項点検し、論理上の欠陥は見つからなかった。ただし文献検索で同一の定理を発見できなかったことを、優先権の確定とは扱わない。

固定 `(14,14,14)` における内部重みの任意遅延と非構成可能性は、Roos と McCullough–Seceleanu の既知の代数を三周期被覆で移す、具体的で有用な帰結である。一般の Koszul locus の非構成可能性も既知であり、この一般現象を新発見としては扱えない。新しい定式化の候補は、**箙を固定した明示的な affine pencil、Ginzburg 複体の内部重み、三つの cut に対する逆双対化複体の有限個の冪の限界**を同時に与える点に限られる。同一の固定三角型での記述は今回確認した文献からは見つからなかった。

`E_W` と Ginzburg dga の比較は標準的 bar–cobar/Koszul 双対性の明示化である。完全対称 `(4,4,4)` 切片の「二次なら Koszul」も Conca–Rossi–Valla の既知定理であり、三角被覆と `64×32` 行列による判定への具体化を帰結として位置付ける。

## 一次資料と適用範囲

| 資料 | 確認箇所 | 本研究との関係 |
|---|---|---|
| Bocklandt, *Graded Calabi Yau algebras of dimension 3*, JPAA 212 (2008), 14–32. [arXiv math/0603558](https://arxiv.org/abs/math/0603558) | Theorem 4.3、Corollary 4.4、arXiv本文p.10 | 標準 potential complex の完全性判定、good potentials の genericity。証明は可算個の Zariski 開集合を用いる。全 good locus の Zariski 開性を証明していない。 |
| Etingof–Ginzburg, *Noncommutative del Pezzo surfaces and Calabi-Yau algebras*, JEMS 12 (2010), 1371–1416. [arXiv 0709.3593](https://arxiv.org/abs/0709.3593), DOI [10.4171/JEMS/235](https://doi.org/10.4171/JEMS/235) | Definition 3.4.3、Lemma 7.1.5、Proposition 7.3.1、v4 pp.12,24–27 | generic の定義は可算個の真閉集合の補集合。CY potential locus は可算開交叉。Proposition 7.3.1(i) は形式的変形 `Φ₀+hΦ′` を Laurent 形式級数体で扱う。固定次数の全係数空間での Zariski 開性ではない。 |
| Polishchuk–Positselski, *Quadratic Algebras*, AMS University Lecture Series 37 (2005), DOI [10.1090/ulect/037](https://doi.org/10.1090/ulect/037) | Chapter 6 §6, pp.127–128 | 3生成元3関係の族で Koszul locus が非構成可能となる既知例を記載。原典は同書[56]。書誌は[著者の出版物一覧](https://users.math.cas.cz/~positselski/)で確認。本文の該当節は原書の公開OCR複製で照合したが、AMS公式全文は今回アクセスできなかった。 |
| Roos, *Commutative non-Koszul algebras having a linear resolution of arbitrarily high order. Applications to torsion in loop space homology*, C. R. Acad. Sci. Paris I 316 (1993), 1123–1128 | Theorem 1′ | 任意に長い線形初期分解。原論文全文は今回直接確認していない。以下の McCullough–Seceleanu の明示的定理を直接の入力として使う。 |
| McCullough–Seceleanu, *Quadratic Gorenstein algebras with many surprising properties*, Arch. Math. 115 (2020), 509–521. [arXiv 2004.10237](https://arxiv.org/abs/2004.10237), DOI [10.1007/s00013-020-01492-x](https://doi.org/10.1007/s00013-020-01492-x) | Theorem 5.1、v2 pp.10–11 | 標数0、整数 `α≥2`。現行稿と同じ6変数13関係の `R_α` の idealization が二次 Gorenstein・非Koszulで、剰余体分解が初めのα段で線形。Hilbert関数 `(1,14,14,1)` を与える。 |
| Grant, *Higher zigzag algebras*, Documenta Math. 24 (2019), 749–814. [arXiv 1711.00794](https://arxiv.org/abs/1711.00794) | Definitions 2.3, 2.5 | cutが独立な場合の `E_W≅Λ!⋉D₃(Λ!)` は高次zigzag代数。`d=2` で符号twistは自明。今回の監査ではこの一般構成の帰属を確認し、直接積表による同定を使用する。 |
| Grant–Iyama, *Higher preprojective algebras, Koszul algebras, and superpotentials*, Compositio Math. 156 (2020), 2588–2627. [arXiv 1902.07878](https://arxiv.org/abs/1902.07878), DOI [10.1112/S0010437X20007538](https://doi.org/10.1112/S0010437X20007538) | Theorem 5.2, v3 p.28；Theorem 5.4 | `Π!→Triv_{d+1}(Λ!)` は一般には準同型のみ。全射性には最高次数と両側socleの一致、同型性にはさらに自明拡大の二次性が必要。`d`-hereditaryの場合の全射性は別定理。 |
| Han–Liu–Wang, *Exact Hochschild extensions and deformed Calabi–Yau completions*, Comm. Algebra 51 (2023), 757–778. [arXiv 1909.02200](https://arxiv.org/abs/1909.02200) | Theorem 6、v1 pp.23–24 | 有限次元complete dg代数の自明拡大のdg Koszul双対はCalabi–Yau completion。通常の二次双対ではなく、導来的双対の定理である。 |
| Keller, *Deformed Calabi–Yau completions*, J. reine angew. Math. 654 (2011), 125–180. [arXiv 0908.3499](https://arxiv.org/abs/0908.3499) | Proposition 4.2、Proposition 6.6、§6.7、Theorem 6.10 | cutを取った半自由dgaのCY completionをGinzburg模型で表す。tensor lengthとcut次数を比較する入力。ここで必要なのは非変形 completion であり、一般の変形completionのCY性に関する追加条件に依存しない。 |
| Piontkovski, *Noncommutative Koszul filtrations*. [arXiv math/0301233](https://arxiv.org/abs/math/0301233) | Proposition 2.1、Corollary 2.2 | 右イデアル族とcolonによるKoszul性の十分条件。三頂点への相対化は標準的。filtration自体を新しい方法としない。 |
| Conca–Rossi–Valla, *Gröbner Flags and Gorenstein Algebras*, Compositio Math. 129 (2001), 95–121, DOI [10.1023/A:1013160203998](https://doi.org/10.1023/A:1013160203998). [出版社](https://www.cambridge.org/core/journals/compositio-mathematica/article/grobner-flags-and-gorenstein-algebras/02FEF74E17EA362CC10F39F643AA1916) | §6、特にTheorem 6.15 | 可換な短いGorenstein代数、generic cubicのKoszul性、四変数完全対称切片の判定。出版社PDFは文字抽出が乱れるため、以下の同著者による再記述と照合。 |
| Conca, *Koszul algebras and Gröbner bases of quadrics*. [arXiv 0903.2397](https://arxiv.org/abs/0903.2397) | Theorems 3.2(1), 3.4、p.5 | 可換apolar代数で `yz=0`、両縮約rank `n−1` ならKoszul filtration。3・4変数では二次性、Koszul性、Hessianの2-minor idealの最大余次元が同値。一般三角テンソルへそのまま適用できない。 |
| Dubois-Violette, *Multilinear forms and graded algebras*, J. Algebra 317 (2007), 198–225, DOI [10.1016/j.jalgebra.2007.02.007](https://doi.org/10.1016/j.jalgebra.2007.02.007). [arXiv math/0604279v4](https://arxiv.org/abs/math/0604279v4) | **2014年改訂v4** §9、pp.27–28 | 3-regularな三重線形形式でも非Koszulの例。旧予想がv4で反例に置換されたことをarXiv metadataが明示。2007年版だけを指定してこの反例を引用しない。 |
| Dubois-Violette–Torrecillas, *Quadratic algebras associated with exterior 3-forms*, J. Noncommut. Geom., DOI [10.4171/JNCG/586](https://doi.org/10.4171/JNCG/586). [出版社PDF](https://ems.press/content/serial-article-files/48248) | Introduction、§7 | 3-regular性と正則性の相違の追加比較。外積3形式に限定しても次元8で反例がある。一般の低次非退化性が正則性を保証しないこと自体は新しくない。 |

Polishchuk–Positselski の[56]は R. Fröberg, T. Gulliksen, C. Löfwall, *Flat one-parameter family of Artinian algebras with infinite number of Poincaré series*, LNM 1183 (1986), 170–191。同書と Positselski の著者公開講演資料の文献表で識別した。今回は原論文本文を未読なので、そこから独自の定理番号を推定して引用していない。

## 固定14型の証明監査

現行 `kz:nonconstructible` の依存関係は次のとおりであり、各段を今回読んだ。

1. 6変数の `R_t` の関係は McCullough–Seceleanu Theorem 5.1 と一致する。重み2の8元基底は全パラメータで維持され、残る3次単項式は表示関係の倍から消える。`y,v` による積から次数1のsocleが零と分かる。
2. `G_t=R_t⋉D₃R_t` は全パラメータでHilbert関数 `(1,14,14,1)`、可換対称Frobenius。socleが次数2に集中することにより、その自明拡大は次数1で生成される。
3. 三次traceの全順列和による `W_t` は係数が `t` に一次。14ラベルを三つの矢印空間に置く。`E_{W_t}` は `G_t` の次数を `Z/3` に記録した被覆であり、次元は `3·30=90`。次数付き自由分解を頂点に展開する完全函手は生成元の次数と最小性を保存する。
4. 整数 `α≥2` では既知定理が非Koszul性と線形初期分解を与える。`p<q≤α` なら `p<α` なので、bar対応により `H^{p−q}(Γ)_q=0`。本文の重み境界は保守的であり、正確な最初の非線形Betti数を余分に仮定していない。
5. 固定重みでは複体が `Q[t]` 上有限自由。大きい整数への特殊化で完全なため、generic rankと `d²=0` から `Q(t)` 上完全。全重みに適用できる。超越的な複素数への代入は `Q(t)` の埋め込みであり、体拡大で完全性を保存する。
6. 直線上に無限個の非正則整数点と無限個の正則超越点がある。複素アフィン直線の構成可能集合は有限または余有限なので、この直線でも全テンソル空間でも正則集合は非構成可能。

**次数に関する訂正:** 遅れるのは内部重み `q`。式 `d=p−q` におけるコホモロジー次数 `d` の絶対値が任意に大きくなるという主張は得られない。本研究が現在引用する入力はその主張を支えていない。

**cutの帰結:** 正則分解の標準比較をcut次数付きで用いる。重みは `3m+j−i`、端点差は `−2,…,2` なので、`α≥3r+2` なら最初のr冪に現れる重みをすべて消せる。三方向のflatteningは `G_t` の次数1生成性から単射。全冪が純なら非完備completionの直和も純となり非正則性と矛盾する。この推論は特定のcutの関係の独立性を必要とし、一般の任意ポテンシャルに無条件適用していない。

## 有限模型の規約と適用上の注意

`kz:equivalence` の積表の結合律とtraceの非退化性は `W` のconcisenessなしで成立する。Koszul性は次数1生成性を含意するが、その生成性を模型の定義時に仮定する必要はない。

通常矢印、逆矢印、頂点loopの `(cohomological degree, weight)` はそれぞれ `(0,1), (−1,2), (−2,3)`。右単純加群 `S_i` を用いると、`Γ` の `i→j` corner は `Ext_E(S_j,S_i)` と対応する。語順を反転した積の双対を使い、内部次数rの双対生成元が左に来る項に `(-1)^{r−1}` を置けば、重み2の巡回微分と重み3のcommutator符号が一致する。この明示を本文に補った。

非完備 `Γ` は重み直和。重み完備版は各コホモロジー次数で重み直積となり、微分は重みを保存するのでcohomologyも直積になる。この斉次設定では負cohomology消滅は同値だが、両dga自体の同型を主張してはならない。

`E_W≅Λ!⋉D₃Λ!` と、`(Jac W)!≅E_W` を区別する必要がある。前者は独立cutから積表で得られる。後者は通常の二次双対に関する主張で、二次性等の条件が必要。Grant–Iyama Theorem 5.2の追加仮定を省いてはいけない。

## 正則開集合の監査と新規性の焦点

### 2026年の Koszul filtration 文献との比較

Emily Berghofer, Lisa Nicklasson, Peder Thompson, Thomas Westerbäck,
*Constructing Koszul filtrations: existence and non-existence for G-quadratic algebras*,
[arXiv:2602.06490v2](https://arxiv.org/abs/2602.06490v2)
（2026-06-15改訂、[一次本文](https://arxiv.org/pdf/2602.06490v2)）も確認した。
Introductionと§2は全体を可換標準次数付き代数 `R=k[x₁,…,xₙ]/I` に限定する。
Theorem 3.8はquadratic Gröbner basisとG-set/strong G-setに対するcolonの線形性、
Theorem 3.9は互いに素なsupportを持つ二項式のreduced quadratic Gröbner basisに対する具体化。
Theorem 4.2はgeneric matrixの2-minor環、Theorem 4.3はquadratic Gröbner basisを持つ
binomial edge idealの環にmonomial Koszul filtrationを与える。
Theorem 1.2（詳細はTheorem 6.4）はG-quadraticでもKoszul filtrationを持たない例の存在を示す。
具体的なTheorem 6.4はExample 6.1の12生成元代数を基礎体 `F₃` 上で扱う。
これらは本稿の非可換三頂点代数、縮約の階数層、双方向の核の鎖、余次元評価を含む定理ではない。
従って `op:chain`・`op:balanced-open` を既知に格下げする直接の包含は認められない。
ただしfiltrationの有無を調べる計算方法の比較文献として有用であり、一般の
G-quadratic性からfiltrationの存在を結論しないという注意を補強する。
**版の注意:** arXiv metadataはv2で旧Theorem 3.7を訂正してTheorem 3.9へ置換したと明記する。
v1のより広い主張をそのまま使わない。

### 等辺型

`op:chain` は両方向無限鎖の存在を用いる。`ann(a_m)=a_{m+1}E` と、2次元以上で `a_m` を含む部分空間の積の全射性を次数別に点検した。2次元前段のcolon超平面に `a_{m−2}` を入れるために負の添字が必要であり、片方向鎖だけに弱めてはならない。

`op:balanced-open` の仮定は三方向すべてについて `dim D_{i,r}≤r−2`、`1≤r≤n−2`、`n≥3`。低階数点への核写像の逆像は次元高々 `n−3` なので、各determinant成分の一般点は次の方向のrank `n−1` 点へ移る。左核が逆写像となり、成分集合を巡回させて関数体上の双方向鎖を得る。この段では非可算性は不要。

失敗集合のincidenceはr個の線形独立な射影点で評価する。評価は独立な全射、fiber次元は少なくとも `r(r−1)` であり、余次元は `r(n−r)(n−r−1)≥2n−4`。これにより非空Zariski開集合が得られる。`n≥5` で「全非零縮約のrank≥n−1」というより強い条件が空になる事実と整合する。

方法の近い既知結果は Conca2009 Theorem 3.2(1)。可換の場合の零化する2元対から、一般の非可換三角型の核の鎖、階数層次元、明示余次元へ進む部分が新規性候補である。generic cubicのKoszul性やKoszul filtrationの存在一般を新規成果と表現しない。

### 非対称型と対称切片

`op:344` の一般型 `(n,n+1,n+1)` について、3条件、積の全射性、`C_bE_1=b^⊥`、3種類のannihilator、前段の選択、colon閉包を点検した。零 `n×2×2` 部分テンソルの排除は不可欠で、単なる最小縮約階数条件だけでは証明できない。開条件の非空性は `n=3,4` に限られ、`n≥5` では第一条件が空になる。

`op:quartic` の「滑らかなdeterminant平面四次曲線なら3条件を満たす」は随伴行列、rank1行・列による因数分解、零2×2blockによる二つの二次式への因数分解で確認した。判別集合とdeterminant曲線の特異性の同値は古典的hyperdeterminant幾何とも近く、そこ自体の優先権は別途GKZとの直接照合が必要。ここで監査できた固有の帰結は、3条件から得る全次数正則性である。

完全対称 `(4,4,4)` 切片では、apolar代数への三周期被覆とCRVの既知分類が主入力。`64×32` 行列のrank31は三角Schur条件の具体化である。一般三重テンソルの全正則locusにこの有限必要十分条件を拡張してはならない。

## 今回の確認範囲と残る作業

- 現行の主要証明を人間が読むのと同じ数学的推論で点検した。形式証明器による確認ではない。
- 個々の巨大行列の整数minor、重み8反例の実計算は本監査では再実行していない。root側の計算検証状態と分ける。
- `kz:constructible-equivalence` は非可算代数閉体、固定箙、有限型族の仮定で正しい初等補題。可算体にそのまま適用しない。
- 同じ固定14型の先行定理、階数層条件による三角型の開集合の先行定理は確認できなかった。検索の不発を完全な新規性証明としては扱わない。
- 優先権比較の次の焦点は、一般三重線形テンソルの零化鎖と既存のexact zero divisor文献、determinant曲線とhyperdeterminantの古典的記述、2-representation-infinite locusの構成可能性に関する文献。
- Roos1993原本、Fröberg–Gulliksen–Löfwall1986原本、PP2005公式全文の未確認部分は残る。ただし固定14型の数学的入力に使うMcCullough–Seceleanu Theorem5.1は一次本文を確認済み。

