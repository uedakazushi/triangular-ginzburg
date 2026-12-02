# White 曲面・syzygy・有限純性の検証コード

2026-12-03 / v2.0

博士論文の [第8章](../../papers/chapters/08-syzygy.tex)・
[付録B](../../papers/appendices/purity.tex) と研究ノートに対応する。
有理数・整数上の行列や多項式を扱い、浮動小数点の閾値による階数判定は使わない。
`data/syzygy/` に保存された証明書と今回の再実行は区別する。
**実際に確認したコマンド・環境・結果は [検証状態](../../research/verification.md) を参照する。**
保存された各証明書が記述する成功範囲を、今回の全計算の再実行記録として読まない。

## 再現手順

Python 3.11 以上、SymPy、python-flint を使用する。依存の版はルートの `requirements.txt` にある。
リポジトリ直下から実行する。

```bash
python code/syzygy/verify_kronecker_syzygy_cycle.py --output data/syzygy/kronecker_syzygy_cycle.json
python code/syzygy/verify_minimal_auxiliaries_346.py --output data/syzygy/minimal_auxiliaries_346.json
python code/syzygy/verify_first_purity_346.py --output data/syzygy/first_purity_346.json
python code/syzygy/verify_356_interpolation.py --output data/syzygy/interpolation_356.json
```

`--output` を省略すれば JSON は標準出力だけに書かれる。
`verify_first_purity_346.py` は同じディレクトリの `verify_minimal_auxiliaries_346.py` を読み込む。
入力係数は各スクリプトに明記され、旧資料やネットワークを実行時に参照しない。

## 各計算が支える主張

| コード | 検査範囲 |
|---|---|
| `verify_kronecker_syzygy_cycle.py` | Kronecker 評価全射の一つの有理数例 |
| `verify_minimal_auxiliaries_346.py` | 関係束の接写像、N_K と G_{K,w} の作用行列、Hom・Ext、拡張の写像 |
| `verify_first_purity_346.py` | 同じ入力で FΛ の一段純性を支える九つの injective–projective 複体 |
| `verify_356_interpolation.py` | 研究ノートの十二点における四次・七次補間 |

博士論文の有限計算を支える主要な証明書は最初の三つである。
補間のコードは、研究ノートの具体例を再生成する入力と手順を保持する。
一般性・全曲面点についての結論には、本文の既約性・開性・層の論証を併用する。

これらの有限計算だけから、全次数 Koszul 性、全ての F 冪の純性、
有限 filtration の帰還閉性は結論しない。
