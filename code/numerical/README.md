# 数値的存在領域と恒等式の再現

2026-12-03 / v2.0

対応する本文は、博士論文の [第2章](../../papers/chapters/02-numerics.tex)・
[第3章](../../papers/chapters/03-segre-obstruction.tex)・[第4章](../../papers/chapters/04-pbw.tex)・
[第5章](../../papers/chapters/05-elliptic-helix.tex) である。
以下は再現手順と保存済み証明書の内容であり、実際の計算実行日・再実行範囲は
[検証状態](../../research/verification.md) を参照する。

## 型の判定

`classify_types.py` は本文の必要条件・十分条件を実装する。標準ライブラリだけで動く。
`YES` は本文に存在証明があること、`NO` は本文に非存在証明があること、
`OPEN` は現在の定理では未判定であることを表す。`OPEN` は非存在を意味しない。
主予想 `conj:existence-classification` は `C≤0, C≠−2` の全型の存在を予想するが、
その未証明部分を分類器に実装して `OPEN` を `YES` へ変更してはならない。
残余族は第2章 `sec:remaining-types`、全次数への構造上の課題は第8章を参照する。

リポジトリ直下から実行する。

```bash
python code/numerical/classify_types.py
python code/numerical/classify_types.py --triple 3 4 5
python code/numerical/classify_types.py --limit 30 --output build/numerical-c30
```

既定の出力は `data/numerical/reduced_c20.csv`、`open_c20.csv`、`summary_c20.json`。
`c≤20` の reduced representative を数える現在の期待値は989型で、内訳は `YES=940`、
`NO=1`、`OPEN=48` である。これは有限窓の集計であり、全体で残る型が48個という意味ではない。
また `a≥6` での存在は `a≤b≤c` と `2c≤ab` を満たす最小代表での系である。
単に昇順で最小成分が大きいという条件だけでは成立しない。

## 記号恒等式

`verify_numerical_identities.py` は SymPy で Hilbert 分母、Serre 多項式、
正値錐の中点、直線束初期値、affine twist 積の Krylov 行列式、六つの階数漸化式を展開する。

```bash
python code/numerical/verify_numerical_identities.py > data/numerical/identities.json
```

これは表示した恒等式の検算であり、既知定理の適用条件や証明全体を機械的に保証するものではない。
Markov 型の多項式増大分類、原始格子の gcd・2進判定などの帰属は
[文献調査](../../research/literature-review.md) を参照する。

## 334型の重み5複体

`weight5_complex.py` は一つの有理係数 `(3,3,4)` テンソルについて、重み5、端点 `0→2` の
Ginzburg 複体を生成する。証明書に記録する期待値は、複体の次元 `(8,163,450,324)`、
微分階数 `(8,155,294)`、コホモロジー次元 `(0,0,1,30)` であり、合成零も厳密に検査する。

```bash
python code/numerical/weight5_complex.py > data/numerical/weight5_complex.json
```

この一つの特殊化だけから全係数の非存在は結論しない。
全係数の結論には本文 `ng:334` の六点配置・30個の独立な双対元・半連続性の証明を使う。
