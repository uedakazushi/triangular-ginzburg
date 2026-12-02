# 補助二論文の先行研究比較

確認日：2026-12-02。対象は `papers/appendices/enlargement.tex` と `papers/appendices/purity.tex`、および対応する現行節ソース。これは公表前の重点的な文献比較であり、全証明の再検証・全引用文献の探索・先取権の確定ではない。以下の「新規候補」は、今回確認した一次資料に同じ具体的主張を見出さなかったことを意味する。

## 1. 現時点の評価

一般的な逆 Serre 関手、高次 preprojective、Koszul 双対、自明拡大の対応は既存理論である。二論文の貢献をこの対応そのものに置くべきではない。具体的な加群・サイクル・核単射と、それらが構成法に与える制約を中心に説明するのが適切である。

| 現行主張 | 位置づけと確認範囲 |
|---|---|
| `fp:finite-certificate` | Tor の長完全列と filtration 長による帰納から得られる十分条件。有限入力の形式を整理する有用性はあるが、それ自体を新しい一般的純性理論と評価しない。同一の定式化の先行掲載は今回未確認。 |
| `fp:prefix-rigidity`, `fp:pd-obstruction` | 導来自己同値と Serre 双対性の直接の帰結。前者の全反復版は HIO の Ext 直交性に含まれる。有限 prefix で十分という局所的定式化や、補助族への適用が本稿の整理点。 |
| `fp:standard-obstruction` | HIO の標準部分圏の分解・直交性を有限 filtration 証明へ適用した帰結。新しい標準部分圏の構造定理ではない。 |
| `fp:minimal-bound`, `fp:exceptionals`, `fp:extension-main` | 新規候補の中心。一般の `(3,4,6)` cut における頂点零成分の下限、退化軌跡から得る21個の例外加群、次元 `(2,5,8)` の拡張加群の一段純性。21という交点数自体は Thom–Porteous の標準的計算であり、加群構成・分解・純性との組合せが比較対象。 |
| `fp:beilinson-certificate` | Beilinson 代数の既知の 2-representation infinite 性を、具体的な三加群と filtration 行列で再現する例。新しい存在定理ではない。 |
| `en:bar`, `en:parity`, `en:relative-cobar` | bar–cobar、自明拡大、有限 filtration のスペクトル系列に基づく明示化。一般機構は既知。特定の二項両側加群複体への表示は計算を可能にするための具体化として扱う。 |
| `en:weight4`, `en:two-point-theorem`, `en:product`, `en:symmetric-all`, `en:weight5` | 特定の拡大式 `W+xYZ+XyZ+XYz` に対する明示サイクルと禁止領域は新規候補。同じ拡大式・入射禁止集合を扱う一次資料は今回未確認。 |
| `en:kernel-injection`, `en:abstract-squarezero` | 二つの乗法核の tensor 積を二因子負コホモロジーへ入れる明示単射が新規候補。導来 tensor 冪が必要であるという一般論と、具体的な単射式・非境界性の証明を分ける。 |
| `en:uniform`, `en:one-sided` | 固定した Sklyanin パラメータ `(2,3,5)` に対する全選択の平方零障害、および片側線形分解の失敗が具体的な候補。Sklyanin 代数の整域性・Koszul 性・Hilbert 級数は既知の入力。 |

**結論の範囲は現行本文で適切に限定されている。** `finite-purity` は一般の `(3,4,6)` cut の全反復純性を証明していない。`en:uniform` は平方零退化の非 Koszul 性であり、元の拡大の非正則性を自動的には導かない。新生成元数を二だけ増す追加微分が退化のクラスを消す可能性が残る。一般の `(4,4,7)` 型の不存在も結論できない。

## 2. 一次資料の具体的な参照箇所

### Herschend–Iyama–Oppermann

*n-Representation infinite algebras*, Advances in Mathematics **252** (2014), 292–342. DOI [10.1016/j.aim.2013.09.023](https://doi.org/10.1016/j.aim.2013.09.023)。本文確認は [arXiv:1205.1272v1](https://arxiv.org/pdf/1205.1272)。

- Proposition 4.9、PDF p.13：preprojective/preinjective の Ext 直交性。
- Proposition 4.15、Lemma 4.16、Theorem 4.17、PDF p.14：全正負反復で加群に留まる regular 部分圏と `C^0=P∨R∨I`。
- Proposition 4.19、PDF p.15：各部分圏の拡大閉性。
- Example 2.15、PDF pp.8–9：Beilinson 代数と逆 Serre の正 twist による既知の存在例。

これらの定理は n-representation infinite 性を仮定する。有限 prefix しか分からない段階に、そのまま全反復版を適用してはいけない。現行 `fp:prefix-rigidity` は有限 prefix の範囲内で別途 Serre 双対性を計算しており、この点は区別されている。

### Grant、Grant–Iyama、Han–Liu–Wang

- Joseph Grant, *Higher zigzag algebras*, Documenta Mathematica **24** (2019), 749–814, DOI [10.4171/DM/693](https://doi.org/10.4171/DM/693)。[arXiv:1711.00794v3](https://arxiv.org/pdf/1711.00794)、Definition 2.5、PDF p.8：Koszul かつ有限大域次元の代数の二次双対から、高次 zigzag を twisted trivial extension として定義する。
- Joseph Grant–Osamu Iyama, *Higher preprojective algebras, Koszul algebras, and superpotentials*, Compositio Mathematica **156** (2020), 2588–2627, DOI [10.1112/S0010437X20007538](https://doi.org/10.1112/S0010437X20007538)。[arXiv:1902.07878v3](https://arxiv.org/pdf/1902.07878)、Corollary 4.3、PDF p.19：Koszul d-hereditary と separable degree-zero の仮定で superpotential 表示。Theorems 5.2/5.4、PDF pp.28–29：higher preprojective の二次双対から graded trivial extension への自然写像。d-hereditary なら全射で、同型には quadraticity の条件がある。
- Yang Han–Xin Liu–Kai Wang, *Exact Hochschild extensions and deformed Calabi–Yau completions*, Communications in Algebra **51** (2023), 757–778, DOI [10.1080/00927872.2022.2113402](https://doi.org/10.1080/00927872.2022.2113402)。[arXiv:1909.02200v1](https://arxiv.org/pdf/1909.02200)、Theorem 6、PDF p.23：有限次元 complete dg 代数の自明拡大の Koszul 双対を CY completion と同定。Theorem 7、PDF p.25 は追加仮定の下の変形版。

これらは有限模型と completion の背景を直接支える。ただし、任意の非 concise テンソルに対して、有限模型が上記の通常の二次双対と同型になると無条件に引用してはいけない。現行の明示 bar–cobar 構成は、その同型を仮定しない形で読める。新規性は一般対応ではなく、選んだ拡大で得られる複体・サイクル・核単射に置く。

### Chan

Daniel Chan, *2-hereditary algebras and almost Fano weighted surfaces*, Journal of Algebra **478** (2017), 92–132, DOI [10.1016/j.jalgebra.2016.11.037](https://doi.org/10.1016/j.jalgebra.2016.11.037)。[arXiv:1604.06141v1](https://arxiv.org/pdf/1604.06141)、Proposition 4.3、PDF p.7 は、weighted projective variety の tilting bundle に対する反標準 twist の Ext 消滅から n-hereditary／n-representation infinite を判定する。現行の有限個の加群・filtration 写像を入力にする十分条件とは入力が異なる。Chan の一般定理から21加群族やその有限閉性が直接得られることは確認していない。

## 3. 近接文献との比較

### Haugland–Sandøy (2026)：本文・定理を確認

Johanne Haugland–Mads Hustad Sandøy, *Higher Koszul duality and connections with n-hereditary algebras*, Mathematische Zeitschrift **313**, article 56 (2026), published 23 June 2026. [出版社全文・DOI](https://doi.org/10.1007/s00209-026-04017-4)。

Theorem 5.2 は、最高次数 a≥1 の有限次元 graded Frobenius 代数、有限大域次元の degree-zero 部分、そこに置かれた basic tilting module T、Nakayama twist に関する T の不変性を仮定する。n-T-Koszul 性と、対応する安定圏の tilting object の自己準同型代数の (na−1)-representation infinite 性を結ぶ。Corollary 5.7 では最高次数一の場合に、degree-zero 部分の n-representation infinite 性と自明拡大の (n+1)-Koszul 性が対応する。Corollary 5.12 は basic n-representation infinite 代数の higher preprojective をこの意味の双対と同定する。

**この (n+1)-Koszul は degree-zero 代数を T とする相対的な概念である。** 本研究の `E_W` の半単純 degree-zero と通常の内部重みに関する Koszul 性と、用語だけで同一視しない。この論文は純性と双対性の既知の枠組みをさらに補うが、21加群や `add Filt(G)` の具体的な閉性を与える定理ではない。


### Cheng (2017)：出版社の抄録まで確認

Zhi Cheng, *Trivial extension of Koszul algebras*, Frontiers of Mathematics in China **12** (2017), 1045–1056, DOI [10.1007/s11464-017-0655-y](https://link.springer.com/article/10.1007/s11464-017-0655-y)。出版社の一次抄録は、Koszul 代数と、その左加群として Koszul な graded bimodule から作る自明拡大が Koszul となる十分条件を述べる。

今回、本文の定理番号・grading shift・生成次数の厳密な規約は確認できなかった。従って本稿への定理の直接適用は保留する。`en:one-sided` を「片側線形分解を要求する既知の十分条件が使えない理由」と説明する際の近接文献である。左線形性の失敗から自明拡大の非 Koszul 性を逆推論してはいけない。


## 4. 検索の限界と次の確認

今回読んだ一次資料と、三角拡大式・Sklyanin 平方零拡大・有限 filtration・21個の例外加群に絞った検索からは、`en:kernel-injection` と `fp:extension-main` をそのまま含む公刊定理を確認できなかった。これは新規性の確定ではない。Morita context や非平坦な amalgamated free product の一般論だけから同じ核単射が既に定式化されている可能性については、追加調査が残る。Cheng 全文の grading 規約、二因子核単射の一般的な類例、21点の退化軌跡に付随する加群の既存記述は、公表前の重点追加項目とする。

この比較では科学計算を再実行しておらず、21点の一般位置・有理数証明書・全 Hom 複体の計算を再検証したとは報告しない。原稿の証明の所在と、今回確認した文献上の位置づけを区別する。
