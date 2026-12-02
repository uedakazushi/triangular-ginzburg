# 係数空間・正則開集合の厳密証明書

2026-12-03 / v2.0

博士論文の [第7章](../../papers/chapters/07-regular-locus.tex) の有限行列、
明示テンソル、パラメータ族に対応する。
保存済み証明書は `data/coefficient/` にある。以下は再現手順であり、実際の計算実行日・再実行範囲・
成否は [検証状態](../../research/verification.md) に記す。一覧全体の再実行を意味しない。

## 環境・入力・出力先

Python 3.11 以上を想定する。全プログラムの利用には、ルートの `requirements.txt` で
SymPy 1.14.0 と python-flint 0.9.0 をインストールする。標準ライブラリだけで動く検査も含む。
以下のコマンドはリポジトリ直下から実行する。

多くの入力テンソルはコード内に固定され、探索結果や過去の資料は必要ない。
例外として `verify_nodal_line_minors.py` と `verify_nodal_line_refined.py` は、
`nodal_pbw_strongrank_certificate.json` を入力に読む。
これは `verify_nodal_pbw_strongrank.py` で生成できる。

証明書の既定の出力先は `data/coefficient/` である。
`TRIANGULAR_CERTIFICATE_DIR` を設定すると、`certificate_io.data_path` を使う既定の入出力先を
別ディレクトリに変更できる。保存済み証明書と新しい計算を比べる場合の例は次の通り。

```bash
TRIANGULAR_CERTIFICATE_DIR=build/checks/coefficient python code/coefficient/verify_nodal_pbw_strongrank.py
TRIANGULAR_CERTIFICATE_DIR=build/checks/coefficient python code/coefficient/verify_nodal_line_refined.py
```

後者の入力先も変更されるため、まず前者で同じディレクトリに入力証明書を生成する。
入力を位置引数で指定できるスクリプトでは、その指定が既定値に優先する。

## 代表的な再現コマンド

```bash
python code/coefficient/verify_smooth_quartic_344.py
python code/coefficient/finite_locus_certificate.py
python code/coefficient/verify_line_schur.py
python code/coefficient/verify_line_boundary.py
python code/coefficient/verify_nodal_pbw_strongrank.py
python code/coefficient/verify_pbw_geometry.py
python code/coefficient/verify_saturation_dimensions.py
python code/coefficient/verify_determinants.py
python code/coefficient/verify_GS.py
python code/coefficient/verify_weight8_witnesses.py
python code/coefficient/verify_344_weight8_refined.py
python code/coefficient/verify_parameter_lines.py --type 344
python code/coefficient/verify_parameter_lines.py --type 444
```

`verify_parameter_lines.py` は有理関数体での演算や特殊化を扱い、有限個のパラメータ標本の
計算から全パラメータの結論を推測する手続きではない。
出力の `scope`、基礎体、重み、例外点の記録を本文の対応する命題と照合する。

## 研究ノートの補助データ

```bash
python code/coefficient/contraction_certificate.py
python code/coefficient/verify_nodal_line_refined.py
```

前者は十六項整数テンソルの小行列式 `1369, 251, -14939` を計算する。
後者は正則直線上の複数の最大小行列式と、有理多項式の最大公約数・Bézout 恒等式を計算する。
`verify_nodal_line_minors.py` は最初の小行列式だけを計算する入口である。

## 計算の意味

- 整数小行列式の非消滅は、本文の Macaulay 行列の判定と合わせ、全縮約に関する条件を認証する。
- 有限体上の完全性は、同じ整数複体の合成零と階数比較により標数零へ移る。
  有限体上の非零コホモロジーだけから標数零での非消滅は結論しない。
- 重み8の非消滅には、有理数上の Hilbert 関数または明示サイクルを使う。
- 有限重みの `PASS` はその重み範囲の主張である。全次数の正則性には本文の
  Koszul filtration、Ore 構造、完全な Gröbner 証明などを使う。

## 補助モジュール

| モジュール | 役割 |
|---|---|
| `certificate_io.py` | 証明書の既定パスと `TRIANGULAR_CERTIFICATE_DIR` による変更 |
| `contraction_certificate.py` | 4×4縮約の三次小行列式と Macaulay 行列 |
| `compressed_koszul.py` | Frobenius 代数上の線形 syzygy の有限重み検証 |
| `hilbert_exact.py` | 三角 Jacobian 代数の有限次数商 |
| `weighted_ginzburg.py` | 固定重みの Ginzburg 複体と整数上の合成零 |
| `exact_linear_algebra.py` | 有理数上の flattening・intertwiner・全関係行列 |
| `flint_rational_function.py` | 有理関数体 Q(q) の厳密演算 |
