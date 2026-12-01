# White 曲面と線形シジジーの先行研究比較

資料確認日：2026年12月2日（Asia/Tokyo）。対象：`papers/sections/syzygy_geometry.tex`、論文 III `papers/white-surface-syzygies.tex`。

## 結論と確認範囲

White 曲面の決定式表示・平面の吹き上げ表示、および決定式多様体上の Ulrich 層の可換な線形自由分解は既知である。本稿の新規性候補は、一般テンソルから作られる三頂点の有限対称 Frobenius 代数 $E_\mu$ の**右イデアル**について、曲面上の点・曲線と零化イデアル、線形表示、最初の数段の極小分解、Kronecker 表現による三段階反復を結び付ける具体的な結果に限定するべきである。

今回、FMMR、Eisenbud–Schreyer、Eisenbud–Fløystad–Schreyer、Brambilla–Ottaviani、Piontkovski の一次資料の該当箇所を確認した。Grant、Grant–Iyama の higher zigzag / higher preprojective の一般的枠組みも照合対象とした。下表の個別の $E_\mu$ の定理と同一の先行定理は確認できなかったが、このことは新規性の証明ではない。原稿に証明があること、今回その証明全体を独立検証したこと、付属の有限行列計算を実行したことは別であり、本追加調査は前二者のうち**文献比較と証明構造の確認**に限る。

## 主張別の整理

| 現行原稿の主張 | 先行研究との関係 | 現時点の扱い |
|---|---|---|
| `sg:white-geometry`：$N=\binom{b+1}{2}$ 点の吹き上げ、$D=bH-\sum E_i$、次数 $b(b-1)/2$、三次曲面・Bordiga・White の族 | FMMR Example 6.2 と同じ一般の決定式曲面。$m=b-3$ と置けば一致する | 既知の幾何。新規性から除外する |
| `sg:hom-test`：$UE_\mu$ の極小三次関係数を $\dim\operatorname{Hom}_{3\mathrm{Kr}}(N_U,M)-1$ として表す | 線形関係の双対・Kronecker Hom の機構は標準的。対象代数と積を含むこの具体的同定は別の主張 | 新規性候補。ただし一般的な Hom/Ext 双対性そのものは主張しない |
| `sg:two-generators`：伴随曲線による二生成元イデアルの線形表示の分類、colon の計算 | 古典的曲線・決定式幾何を利用するが、可換座標環の定義イデアルの分解とは異なる | $E_\mu$ の右イデアルへの具体的応用が新規性候補 |
| `sg:annihilators-theorem`：$b\ge4$ における全 $z\in\mathcal S$ の $\operatorname{Ann}(z)=K_zE_\mu$、非例外 $x$ の零化イデアルの鎖 | White 曲面の存在から自動的には出ない。積の全次数を確認する必要がある | 証明を保持すべき新規性候補 |
| `sg:uniform-theorem`：$b\ge5$ の全曲面点で $K_zE_\mu$ が線形表示をもつ | Brambilla–Ottaviani の一般二重点補間を入力とする。階数二の層と wedge による Hom の一様制御が具体的な追加内容 | 本稿の中心的な新規性候補。「一般の点」より強い全点一様性を明示する |
| `sg:cycle`：三回の syzygy を Kronecker 埋め込みへ戻す式と反復四条件 | Auslander–Reiten 双対性や評価写像は既知の道具。対象の加群・次数・積を明示した反復は別の具体的計算 | 新規性候補。BGG そのものや新たな一般 AR 双対性と称さない |
| `sg:fifth-theorem`：$b=5$ の非例外方向の稠密開集合で $(1,1,3,4,10)$ | 一つの厳密階数証明書と開性から導く有限段の結果 | 証明書に依存する新規性候補。全曲面点・全段の線形性に広げない |

## 一次資料で確認した比較

### FMMR：決定式曲面の幾何は既知

E. Fatighenti, F. Meazzini, G. Mongardi, A. T. Ricolfi, *Hilbert squares of degeneracy loci*, Rendiconti del Circolo Matematico di Palermo, Series 2 **72** (2023), 3153–3183. [arXiv:2204.00437v1](https://arxiv.org/abs/2204.00437v1), [DOI](https://doi.org/10.1007/s12215-022-00832-w)。

一次資料の **Example 6.2, arXiv PDF p.15** を確認した。$s=m+3,n=3$ の一般決定式曲面 $S_m\subset\mathbb P^{m+3}$ は、$\binom{m+4}{2}$ 点で平面を吹き上げたものとなる。$m=0$ が三次曲面、$m=1$ が Bordiga 曲面であり、一般の $m$ が White 曲面である。本稿の $b=m+3$ と一致する。この例は $E_\mu$ の零化イデアルや極小射影分解を主張していない。

### Eisenbud–Schreyer：White 曲面に関連する既知の線形分解

D. Eisenbud, F.-O. Schreyer, with an appendix by J. Weyman, *Resultants and Chow forms via exterior syzygies*, Journal of the American Mathematical Society **16** (2003), no. 3, 537–579. [arXiv:math/0111040v1](https://arxiv.org/abs/math/0111040v1), [DOI](https://doi.org/10.1090/S0894-0347-03-00423-5)。

**Example 2.4 とその直前、arXiv PDF pp.10–11（刊行版 p.549）** を確認した。Bordiga–White 曲面を明示的に含む線形決定式多様体上に階数一 Ulrich 層があり、その線形分解を Eagon–Northcott 型の複体から得る。ここで扱うものは、射影空間の可換多項式環上の加群、外積代数を用いた Chow 複体、および Ulrich 層である。

したがって「White 曲面上で線形 syzygy を初めて得た」という広い主張は不適切である。一方、本稿のテンソルに依存する三頂点の $E_\mu$ の右イデアルの分解と同一であることも、この結果だけからは導けない。原稿では両者の環と加群の違いを明記し、その間に具体的な関手・同値を構成していない限り、同一視しない。

### EFS：BGG と線形部分の機構

D. Eisenbud, G. Fløystad, F.-O. Schreyer, *Sheaf cohomology and free resolutions over exterior algebras*, Transactions of the American Mathematical Society **355** (2003), no. 11, 4397–4426. [arXiv:math/0104203v2](https://arxiv.org/abs/math/0104203v2), [DOI](https://doi.org/10.1090/S0002-9947-03-03291-4)。

一次資料の **Theorem 3.1（PDF p.12）**、**Theorem 3.4（PDF p.15）**、**Theorem 3.7（PDF p.17）** を確認した。外積代数 $E=\bigwedge V$ と $S=\operatorname{Sym}(V^*)$ の BGG 対応を用い、極小分解の線形部分、十分先でのその完全性、分解間の reciprocity を記述する。これらは線形部分を幾何・ホモロジーから理解する一般的先行研究である。

本稿の $E_\mu$ は一般のテンソルで決まる三頂点代数で、外積代数ではない。その Koszul 性が未証明の範囲で EFS の外積代数の定理を直接適用して全段線形性を得ることはできない。`sg:cycle` は、対象固有の積を直接記述し、四条件を各反復で検査する命題として位置付けるのが正確である。

### Brambilla–Ottaviani：全点一様性の証明の入力

M. C. Brambilla, G. Ottaviani, *On the Alexander–Hirschowitz theorem*, Journal of Pure and Applied Algebra **212** (2008), 1229–1251. [arXiv:math/0701409v2](https://arxiv.org/abs/math/0701409v2), [DOI](https://doi.org/10.1016/j.jpaa.2007.09.014)。

**Theorem 2.4, PDF p.6** は、平面上の一般二重点が次数 $d$ の曲線に独立な条件を課すことを述べる。例外は $(d,k)=(2,2),(4,5)$ のみ。本稿は $d=b+2\ge7$, $k=N-2$ を用い、$3(N-2)-\binom{b+4}{2}=b^2-2b-12>0$ から該当空間の消滅を得る。この入力自体は既知。本稿固有の部分は、一般点の補間を各 $z$ に付随する層の Hom の一様制御へ結び付ける議論である。標数零、一般の点配置という仮定を保持する必要がある。

### Koszul filtration と有限段の線形性

D. Piontkovski, *Noncommutative Koszul filtrations*, [arXiv:math/0301233v1](https://arxiv.org/abs/math/0301233v1)。**Definition 4 と Proposition 2.1, PDF p.7** を確認した。線形生成の右イデアル族が適切な colon 条件で閉じていることが Koszul filtration の要件であり、そのとき各イデアルが線形分解をもつ。

本稿 `sg:flags` の線形表示をもつ旗だけでは、この colon 閉性も全段の線形性も保証しない。現行原稿の「線形表示」「線形分解」「Koszul filtration」を区別する注意は維持するべきである。原文は connected standard algebra の設定なので、三頂点の半単純基底への使用は原稿の相対版の議論による。

## 完成度と残る比較課題

現行原稿は全 $z$ の線形表示、一般 $b=5$ の五項、全段線形性の反復条件を区別している。$(3,5,6)$ の Ginzburg 正則性を結論しないという限定も適切である。$\operatorname{Ann}(x)=z(x)E_\mu$ の記述では $x\notin\{p_i\}$ を保持し、例外方向は別の二生成元の場合として扱う。

古典的な可換 syzygy 文献として、A. V. Geramita–A. Gimigliano–Y. Pitteloud, *Graded Betti numbers of some embedded rational n-folds*, Math. Ann. **303** (1995), 363–380、および Geramita–Gimigliano–Miró-Roig の *Sharp bounds for the module of syzygies of the ideal of certain rational surfaces* がさらに比較対象となる。書誌は [Gimigliano 本人の文献一覧](https://www.dm.unibo.it/~gimiglia/pubbl.htm)（項目18・19）で確認したが、今回の時間範囲では両論文の全定理を一次本文で検証していない。この点を残したまま新規性を完全確認済みとは報告しない。

今回の調査からは、幾何の同定や一般 BGG 理論を独自成果として数える必要はなく、$E_\mu$ に固有の右イデアル・全点一様性・三段階評価写像の具体式に研究の寄与を集中できる。公開前には、これらの具体的定理の証明監査と可換 syzygy 文献からの直接導出可能性の検討を継続する。
