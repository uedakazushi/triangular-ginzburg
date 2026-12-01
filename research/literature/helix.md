# 楕円 helix・算術条件・Calabi–Yau completion の先行研究監査

資料確認日: 2026-12-02。版: 1。対象: 現行主原稿の `papers/sections/numerical_geometry.tex`、主として `ng:lattice`–`ng:completion`、ならびに特異曲線と White 曲面の既知入力。これは全原稿の完全検証報告ではなく、この範囲の一次資料比較と証明の点検である。

## 1. 結論と新規性の境界

**原始整数ベクトル三つの行列式を実現する gcd・2進付値条件は、既に Öztürk (2025), Proposition 2.3(i) にある。** 現行原稿の `ng:lattice` と、その二周期版 `ng:two-period` を独立の新定理として位置付けてはいけない。Öztürk の証明は現行原稿と同じ一次 Diophantine 方程式と中国剰余定理による構成であり、単なる類似結果ではない。

一方、**この既知の算術条件を、$C<0$ の全ての矢印数に対する非常に強い三周期楕円 helix の存在必要十分条件へ変換する部分は、新規性候補として残る。** そのために必要な追加部分は、三周期漸化式の行列式平面上の正値錐の正確な記述 (`ng:cone`) と、その錐の内部へ原始数値類を明示的に移す構成である。Chan–Nyman (2026), Proposition 10.2 は十分条件を与えるが、指定矢印数のこの必要十分条件を与えていない。検索で同一定理は発見されなかった。ただし、これは新規性が論理的に確定したという意味ではない。

球面 helix から acyclic exceptional helix への移行、及び cut algebra の Calabi–Yau completion と通常の Ginzburg dg 代数との同定は、それぞれ Okawa–Ueda と Keller の既知結果の適用である。Keller の Theorem 6.10 には著者訂正があり、関係基底が関係イデアルを実際に生成する仮定を明記する必要がある。本件の純二次 cut algebra はこの仮定を満たす。

| 対象主張 | 一次資料との関係 | 現時点での扱い |
|---|---|---|
| 三つの原始 $\mathbb Z^2$ ベクトルの指定行列式、pairwise gcd 一致・2進例外 | Öztürk, Prop. 2.3(i), §2.4 | 既知。引用の上で証明を再掲可 |
| 固定階数二周期の整数解条件 | 同じ命題の直接の書換え。Chan–Nyman 2025, Props. 6.2–6.3 と比較可能 | 既知判定の適用。独立の新規性を主張しない |
| 三周期変換行列・固有値・行列式平面 | Chan–Nyman 2026, Props. 5.3–5.5, 7.2 | 既知の数値構造 |
| 全正負方向の本項・中間項の正値性を一つの整数二次不等式で判定 | 現行 `ng:cone` は CN26 の十分条件より精密 | 新規候補。今回の証明読解と恒等式検算で致命的な穴は未発見 |
| \$C<0$・指定矢印数に対する楕円 helix の算術的必要十分条件 | 上記錐と既知格子判定・安定束理論の組合せ | 主たる新規候補 |
| 同条件による Ginzburg 正則ポテンシャルの存在 | OU20, Thm. 5 と Keller11, Thm. 6.10 の適用 | 新規候補定理の帰結。移行機構自体は既知 |
| 楕円 helix の多項式増大・Markov 数・noetherian 性 | CN26, Thms. 1.1–1.2, Prop. 5.7, §7–9 | 楕円 helix の範囲では既知 |
| 単純束・球面対象を使う節点・カスプ拡張 | BK06, Cor. 4.5, Prop. 4.13; BDG12, Thm. 1.2 | 既知構造の適用。指定矢印数の総合判定は新規候補 |
| White 曲面の決定式・吹き上げ表示 | FMMR23, arXiv Example 6.2 | 既知。零化イデアル・syzygy の主張と区別 |

## 2. 算術条件の一致を確認する辞書

Öztürk は、有向単純閉曲線の algebraic intersection numbers を指定する。非零の三つの整数 $(m_{12},m_{13},m_{23})$ の場合、トーラス上の実現は原始整数ベクトルの実現と同じである。現行原稿との対応は

$$
(m_{12},m_{13},m_{23})=(A,H,B),\qquad
w_0=(1,0),\quad w_1=(u,A),\quad w_2=(v,H).
$$

最後の交点数条件は $Hu-Av=B$。Öztürk の条件 $\triangle$ は pairwise gcd の一致、条件 $\circledast_2$ は三つの2進付値が同じ正整数になる場合の除外である。Proposition 2.3(ii)–(iii) は $SL_2(\mathbb Z)$ による全解の記述も含み、Corollary 2.4 は各素数で一つ又は二つの剰余類を除くことを記述する。これは `ng:lattice` の中国剰余定理による証明と一致する。

二周期の式 $rv-su=d$ は、原始ベクトル $(0,-1),(r,u),(s,v)$ の三つの行列式を $(r,s,d)$ と指定する場合である。従って `ng:two-period` も同じ既知命題の直接の系である。CN25 の Proposition 6.2 は gcd 等式の必要性、Proposition 6.3 は共通 gcd が奇数の場合の十分性を述べる。偶数を含む形でこの比較を述べることには説明上の価値があるが、算術結果の初出として本研究を扱うことはできない。

主要一次資料: Ferit Öztürk, *Curves on surfaces with prescribed pairwise intersection numbers*, arXiv:2508.16323v1, 2025-08-22。
[抄録・版情報](https://arxiv.org/abs/2508.16323) / [PDF](https://arxiv.org/pdf/2508.16323)。§2.2（printed p.6）の2進条件、§2.4（pp.7–9）、Proposition 2.3 と Corollary 2.4（p.9）。

## 3. 正値錐から束を作る部分の点検

以下は現行原稿自身の計算の点検であり、既存文献からの引用ではない。
$h=ab-c$、$D=b^2-C=ch-a^2$、$L=2-C$ と置く。\$C<0$ なら $h,D>0$、$L>2$。初期階数の平面は

$$
\mathcal P=\{br_0-hr_1+ar_2=0\}.
$$

現行原稿の周期行列 $T$ と CN26, Equation (5-4) は同じ数値変換である。その平面上の固有値は $\lambda_\pm=(L\pm\sqrt{L^2-4})/2$。現行原稿は正の固有ベクトル

$$
v_\lambda=\left(1,\frac{b+a q_\lambda}{h},q_\lambda\right),\qquad
q_\lambda=\frac{h\lambda+c}{D}
$$

を使い、中間階数も両固有半直線上で正であることを直接確認する。任意の整数初期値の全方向正値性は、両固有ベクトルの正係数の線形結合であることと同値になる。境界半直線を除けるのは $L^2-4$ が平方数でないためであり、ここで整数性が本質的である。実数初期値に同じ厳密不等式を主張してはいけない。

従って正値錐を

$$
r_0>0,\qquad
F(r_0,r_2)=D r_2^2-(hL+2c)r_0r_2+(a^2-C)r_0^2<0
$$

と表す部分の論理は整合する。明示的な数値類選択では、既知格子判定で得た $w_0=(1,0),w_1=(u,a),w_2=(v,h)$ に対し、原始線形形式の係数を $(2Dh,hL+2c-2Dv)$ の gcd で約したものとする。元の三ベクトルでの値は、共通因子を除く前に

$$
(2Dh,\ 2Db+a(hL+2c),\ h(hL+2c))
$$

となり、$F=-Dh^4(L^2-4)<0$。この線形形式を $SL_2(\mathbb Z)$ の第一行に補完すれば原始性を失わず正値錐内の階数を得る。

今回、SymPy による有理関数の厳密記号計算で、(i) $Tv_\lambda=\lambda v_\lambda$ modulo $\lambda^2-L\lambda+1$、(ii) $(b,-h,a)T=(b,-h,a)$、(iii) 上の $F$ の明示値、(iv) 二つの境界傾きの積の恒等式、を確認した。これは恒等式の検算であり、定理全体の形式証明器による検証ではない。

Chan–Nyman 2026 の Proposition 10.2 は、初期階数比・中間階数・三つの Hom 次元に有限個の十分不等式を課す。現行原稿が提示する「任意の指定矢印数に対する存在の必要十分性」はその命題の表現の言い換えではない。新規性の中心はこの違いに置くのが妥当である。

## 4. 幾何と dg 代数の間の依存関係

### 4.1 安定束と mutation

滑らかな楕円曲線について、CN24 の Theorem 6.6 と Lemma 7.6 は、傾きの異なる安定束間の評価・余評価の最大階数と安定な核・余核を扱う。Theorem 7.14 は数値 mutation の全階数の正値性を束の helix 構成へ移す入力である。指数増大する正則 indexed algebra の構成それ自体は既知である。

節点・カスプを含む既約 Weierstraß 曲線については、BK06, Corollary 4.5 により単純層は安定であり、Proposition 4.13 は球面対象が単純ベクトル束又は滑らかな点の長さ1 torsion 層の shift であることを与える。BDG12, Theorem 1.2 は、被約平面三次曲線の単純束の階数・全次数が互いに素であることと、そのような数値類での束の存在を与える。現行 `ng:evaluation` の twist の振幅と仮想階数を使う論証はこの分類の範囲内で成立する。

この論証に reducible Kodaira cycle 上の任意の球面対象が束の shift だという仮定を混ぜてはいけない。Opper の論文はそのような単純な分類が一般には成り立たないことを説明する。現行原稿は構成定理を既約曲線に限り、Kodaira cycle を原始数値類の必要条件にだけ使用しているため、その点の混同はない。

### 4.2 Acyclic spherical helix から completion

Okawa–Ueda 2020, Definition 4 と Theorem 5 は、全ての前向き Hom が0次に集中する spherical helix から acyclic exceptional helix を与える。これは単なる導来同値の主張より強い。現行原稿は $\operatorname{Perf}(E)$ でこの条件を傾きの厳密増加から確認し、有限次元 directed algebra $\Lambda$ を取り出す。

合成写像 $\operatorname{Hom}(S_0,S_1)\otimes\operatorname{Hom}(S_1,S_2)\to\operatorname{Hom}(S_0,S_2)$ の全射性により、$\Lambda$ は $a,b$ 本の矢印と $c$ 次元の二次関係を持ち、大域次元は高々2である。例外 helix の前向き Hom 集中を用いると、$\theta=\operatorname{RHom}_{\Lambda^e}(\Lambda,\Lambda^e)[2]$ の全導来テンソル冪が0次に集中し、$\Pi_3(\Lambda)=T_\Lambda^{\mathbf L}(\theta)$ も0次に集中する。この具体的な argument が必要であり、AS-regular という名称だけを経由して集中性を主張してはいけない。

Keller, Theorem 6.10 により、この undeformed completion は $W=\sum_j\rho_jz_j$ の通常の Ginzburg dg 代数と quasi-isomorphic である。非捩れの completion を用いるため、折り畳んだ indexed algebra が非捩れかという別の問題を仮定する必要はない。

**訂正の適用確認:** 著者の *Correction to ‘Deformed Calabi–Yau completions’* は、最小関係の代表集合が関係イデアルを実際に生成することを Theorem 6.10 に追加する。本件は表示された二次関係空間の基底を使うため満たす。別の 2018 erratum は一般の変形パラメータの negative cyclic lift を要求するが、本件はパラメータ0であり障害はない。両訂正を文献に追加すべきである。

### 4.3 AS-regular の用語

Okawa–Ueda, arXiv:2508.04986 の正式題名は *Marked Artin–Schelter surfaces of del Pezzo types* である。§2 は AS-regular の定義に polynomial growth を含める。この論文を「増大条件なしの AS–Ginzburg 同値定理」として参照するのは誤りである。現行原稿のように、まず Ginzburg 正則を負次数コホモロジー消滅で定義し、増大を別に論じる方が明確である。

同論文の moduli の開性の主張も、marked del Pezzo type という適用範囲を保って使う必要がある。任意の三角テンソル係数空間の正則 locus が Zariski open であるという一般定理へ拡張してはいけない。

## 5. 増大・Markov・幾何的障害に関する帰属

CN26 は、三周期楕円 helix の noetherian 性、多項式増大、scaled Markov triple の関係を既に扱う。同論文の式 $x^2+y^2+z^2=xyz$ の正整数解は、古典的 Markov 方程式 $u^2+v^2+w^2=3uvw$ の三つ組の3倍である。elliptic helix 由来の範囲で「Markov の場合のみ多項式増大」を新結果として掲げることはできない。任意の Ginzburg 正則三角ポテンシャルへの数値 Hilbert 行列による拡張は、Bocklandt・Gaddis–Rogalski 等との別途比較が必要であり、この報告ではその独立新規性を判定しない。

現行 `ng:primitive-curves` の Kodaira cycle 部分では、Opper, Theorem 6.2 の autoequivalence の推移性が球面 perfect object の原始数値類を与える。この結果と Öztürk の格子条件を組み合わせた反標準制限の非埋込み障害は、既知入力からの具体的な応用として記述できる。orbifold 曲線部分と Serre スペクトルによる全ての非埋込み主張は今回の精読対象外であり、ここから検証済みと推定してはいけない。

## 6. White 曲面の比較

FMMR, *Hilbert squares of degeneracy loci*, arXiv:2204.00437v1 の Example 6.2（printed p.15）は、$m=b-3$ とすると、一般の $3\times b$ 線形行列の階数2 locus $\mathcal S\subset\mathbb P^b$ が $\binom{b+1}{2}$ 点での $\mathbb P^2$ の吹き上げであることを明記する。$b=3$ の三次曲面、$b=4$ の Bordiga 曲面も同じ箇所にある。従って現行論文IIIの「幾何学的構成そのものを新しい結果とはしない」という帰属は正しい。

この既知の White 曲面上で finite Frobenius algebra の零化イデアル・線形表示・後続 syzygy を一様に記述する部分は、別の数学的主張である。本報告はその新規性及び全証明を検証していない。

## 7. 一次資料の参照箇所と書誌

ページ番号は、特記しない限り下記 PDF に印刷された論文内ページである。出版版と arXiv 版の番号は一致しない場合がある。

1. **Öztürk 2025**: Ferit Öztürk, *Curves on surfaces with prescribed pairwise intersection numbers*, arXiv:2508.16323v1. [抄録](https://arxiv.org/abs/2508.16323), [PDF](https://arxiv.org/pdf/2508.16323)。Theorem 1.1 p.2、§2.2 p.6、§2.4 pp.7–9、Proposition 2.3 / Corollary 2.4 p.9。
2. **CN24**: Daniel Chan and Adam Nyman, *Noncommutative linear systems and noncommutative elliptic curves*, Transactions of the AMS 377 (2024), 1957–1987. [著者PDF](https://faculty.nymana.wwu.edu/ncelliptic.pdf), [arXiv:2211.12465](https://arxiv.org/abs/2211.12465)。著者PDFの Theorem 6.6 p.24、Lemma 7.6 pp.26–27、Theorem 7.14 p.29、Theorem 7.23 p.31、Theorem 8.11 p.37。
3. **CN25**: Daniel Chan and Adam Nyman, *Two-periodic elliptic helices: classification and geometry*, arXiv:2511.09825v1. [PDF](https://arxiv.org/pdf/2511.09825)。Theorem 1.2 p.2、Propositions 6.2–6.3 p.14。著者ホームページでは Journal of Noncommutative Geometry 掲載予定とされるが、巻頁未確認のため arXiv 識別子を正確な参照として保つ。
4. **CN26**: Daniel Chan and Adam Nyman, *Three-periodic helices on elliptic curves and their associated regular algebras*, arXiv:2604.21900v2, 2026-10-21. [版指定](https://arxiv.org/abs/2604.21900v2), [PDF](https://arxiv.org/pdf/2604.21900v2)。Theorems 1.1–1.2 p.2、Theorem 3.7 pp.8–9、Propositions 5.3–5.7 pp.11–13、Theorem 6.3 pp.13–14、Propositions 7.2–7.3 p.16、Proposition 10.2 p.22、Examples 10.3–10.4 p.23。著者サイトの別PDFにはページ付けの異なる版があるので引用版を固定する。
5. **OU20**: Shinnosuke Okawa and Kazushi Ueda, *AS-regular algebras from acyclic spherical helices*, arXiv:2007.07620v1. [PDF](https://arxiv.org/pdf/2007.07620)。Equation (22) p.3、Definitions 3–4 / Theorem 5 p.4。
6. **OU25**: Shinnosuke Okawa and Kazushi Ueda, *Marked Artin–Schelter surfaces of del Pezzo types*, arXiv:2508.04986v1. [PDF](https://arxiv.org/pdf/2508.04986)。§2 pp.2–3、Definition 3.1 p.4、§5 / Proposition 5.1。AS-regular の定義に polynomial growth を含む。
7. **Keller11**: Bernhard Keller, *Deformed Calabi–Yau completions*, with an appendix by Michel Van den Bergh, J. reine angew. Math. 654 (2011), 125–180, DOI 10.1515/CRELLE.2011.031. [著者版PDF](https://webusers.imj-prg.fr/~bernhard.keller/publ/KellerDeformedCYCompletionsAuthor.pdf), [arXiv:0908.3499](https://arxiv.org/abs/0908.3499)。Theorem 6.10 は著者版 printed p.35（通し頁では159に対応）。
8. **Keller correction**: Bernhard Keller, *Correction to ‘Deformed Calabi–Yau completions’*. [著者訂正PDF](https://webusers.imj-prg.fr/~bernhard.keller/publ/KellerCorrCYCompletion.pdf)。1頁、Theorem 6.10 の関係生成仮定。
9. **Keller18 erratum**: Bernhard Keller, *Erratum to ‘Deformed Calabi–Yau completions’*, arXiv:1809.01126v1. [PDF](https://arxiv.org/pdf/1809.01126)。undeformed completion は Theorem 1.1 p.1、変形パラメータに関する修正は §2 pp.4–5。
10. **BK06**: Igor Burban and Bernd Kreußler, *Derived categories of irreducible projective curves of arithmetic genus one*, Compositio Mathematica 142 (2006), 1231–1262. [arXiv:math/0503496v2](https://arxiv.org/abs/math/0503496), [PDF](https://arxiv.org/pdf/math/0503496)。Corollary 4.5 p.23、Proposition 4.13 pp.28–29。
11. **BDG12**: Lesya Bodnarchuk, Yuriy Drozd and Gert-Martin Greuel, *Simple vector bundles on plane degenerations of an elliptic curve*, Transactions of the AMS 364 (2012), 137–174. [arXiv:0903.4966](https://arxiv.org/abs/0903.4966), [MFO著者版PDF](https://publications.mfo.de/bitstream/handle/mfo/1154/OWP2009_20.pdf?isAllowed=y&sequence=1)。Theorem 1.2 printed p.3、PDF index4（表紙等を含む）。
12. **Opper**: Sebastian Opper, *Spherical objects, transitivity and auto-equivalences of Kodaira cycles via gentle algebras*, arXiv:2011.08288v4. [PDF](https://arxiv.org/pdf/2011.08288)。Theorem 6.2 p.23、Introduction pp.1–3。出版情報は現行参考文献に JEMS 28 (2026), 171–236 とあるが、今回その巻頁の独立確認までは行っていない。
13. **FMMR23**: Enrico Fatighenti, Francesco Meazzini, Giovanni Mongardi and Andrea T. Ricolfi, *Hilbert squares of degeneracy loci*, Rendiconti del Circolo Matematico di Palermo, Series 2, 72 (2023), 3153–3183, DOI 10.1007/s12215-022-00832-w. [arXiv:2204.00437](https://arxiv.org/abs/2204.00437), [PDF](https://arxiv.org/pdf/2204.00437)。Example 6.2 p.15。

## 8. 引用・適用上の要点

- `ng:lattice` に Öztürk の Proposition 2.3(i) を明記し、CRT パラメータ選択には Corollary 2.4 も引用する。
- `ng:two-period` は既知判定の書換えとして扱う。CN25 の奇数 gcd の部分的十分条件との比較は保持してよい。
- Introduction では、既知の行列・スペクトル・算術を独立の新規成果として列挙せず、正値錐・指定矢印数の必要十分性・通常 Ginzburg ポテンシャルへの応用を中心に置く。
- `ng:evaluation` の BK 引用を Corollary 4.5 and Proposition 4.13 とする。
- `ng:completion` に Keller の二つの訂正と、本件で追加仮定を満たす理由を短く補う。
- 「AS-regular」と「Ginzburg regular」の同義扱いは、増大規約を宣言した範囲に限定する。OU25 を一般的同値定理として引用しない。
- 指定矢印数の楕円判定については「既知の数値・格子理論を結合した新規候補。今回の一次資料調査では同一の主張は未確認」と記録する。検索の不存在をもって優先権の確定としない。

調査範囲: 楕円 helix、三周期/二周期分類、Markov 増大、primitive vectors の指定 determinants、トーラスの交点数、singular genus-one curves、CY completion の著者訂正、White surfaces を、arXiv・著者サイト・出版者/MFO一次資料で横断した。外部PDFや検索ログの大量保存は行わず、再開に必要な書誌と具体箇所を上に集約した。
