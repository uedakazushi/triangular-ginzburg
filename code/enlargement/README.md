# 同時拡大と平方零退化の厳密証明書

2026-12-03 / v2.0

博士論文の [付録A](../../papers/appendices/enlargement.tex) の入射サイクル、
対称型の一様障害、二点障害、
Sklyanin corner、形式的 adjugate、二因子の核単射と、研究ノートの行列正規形・検出汎関数を扱う。
`results/` の七つの JSON は保存済み証明書である。その存在や `PASS` 表示は、今回全てを再実行した
という意味ではない。実際の再実行範囲は [検証状態](../../research/verification.md) に記す。

## 環境と実行

Python 3.11 以上、SymPy を使用する。正規形の二次性検証は python-flint も使う。
依存の版はルートの `requirements.txt` に固定している。入力はコード内にあり、
実行時に旧資料・外部サービス・ネットワークを参照しない。
以下はリポジトリ直下から実行する。

```bash
python code/enlargement/verify_incidence_enlargement.py > code/enlargement/results/incidence.json
python code/enlargement/verify_enlargement_second_obstruction.py > code/enlargement/results/weight5.json
python code/enlargement/verify_symmetric_enlargement_obstruction.py > code/enlargement/results/symmetric.json
python code/enlargement/verify_two_point_enlargement.py > code/enlargement/results/two_point.json
python code/enlargement/verify_enlargement_one_f.py --output code/enlargement/results/one_factor.json
python code/enlargement/verify_enlargement_two_f.py --output code/enlargement/results/two_factors.json
python code/enlargement/verify_enlargement_normal_form.py --output code/enlargement/results/normal_form.json
```

## 証明書の対応

| ファイル | 検査する内容 |
|---|---|
| `incidence.json` | 重み4のサイクル、境界を消す係数、量子型の入射式 |
| `weight5.json` | 三つの基本入射条件を避ける重み5の障害 |
| `symmetric.json` | 対称型の重み7サイクルと三語の検出汎関数 |
| `two_point.json` | 二つの rank-one 関係からの障害、Sklyanin の入射三次式 |
| `one_factor.json` | adjugate 恒等式、corner の関係比較、全次数 Hilbert 行列の恒等式 |
| `two_factors.json` | 二因子サイクル、五つの独立な検出汎関数、対照例 |
| `normal_form.json` | 行列 L1・L2、五次元零化空間、片側加群障害、平方零代数の二次性 |

`normal_form.json` の二次性の検査は、法 `1000003` の最大階数を標数零へ移す。
自由語恒等式・関係比較・零化核・検出汎関数には有理数または表示した整数多項式環での厳密演算を使う。

## 結論の範囲

旧矢印型 `(3,3,6)` と固定 Sklyanin パラメータ `(2,3,5)` は別の量である。
一因子複体の全次数単射性と、任意の非零選択に対する平方零代数の非 Koszul 性には、
本文の corner 表示・整域性・核単射の証明を使う。有限の Hilbert 表から推論しない。

平方零退化の非 Koszul 性は、元の拡大ポテンシャルの非正則性を含意しない。
元の拡大には新生成元数を二増す追加微分があり、その transgression は別の問題である。
このコード群は `(4,4,7)` 型全体の存在または非存在を証明するものではない。
