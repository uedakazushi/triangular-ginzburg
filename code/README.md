# 再現計算の入口

2026-12-03 / v2.0

ここには現行原稿の有限行列、整数テンソル、恒等式、明示サイクルを再現するコードを置く。
保存済みの JSON 証明書と、日付を付して記録した計算の実行結果は区別する。
**実際の実行結果・未実行項目・組版状況の正本は [検証状態](../research/verification.md) である。**
各 README のコマンドは再現手順であり、一覧の全コマンドを今回完走したという意味ではない。
文書の日付更新だけで、計算結果を再検証済みとはしない。

## 環境と実行場所

Python 3.11 以上を想定し、全コードを利用する場合はリポジトリ直下から次を実行する。
実際の再検証に使った Python とパッケージの版は検証状態に記す。

```bash
python -m pip install -r requirements.txt
```

依存は `sympy==1.14.0` と `python-flint==0.9.0` で固定している。
`numerical/classify_types.py` は標準ライブラリだけで動く。
計算の入力はコード内の明示係数、`koszul/integer_tensors.json`、または明記された JSON であり、
過去の会話・旧原稿・外部の検索結果を実行時に必要としない。

## 主要な検査をまとめて再実行する

```bash
python code/verify_core.py
```

この入口は選定した主要な検査を実行し、出力を `build/checks/` に置く。
全スクリプト・全数学的主張を網羅する検査ではない。選定内容と結果を検証状態で確認する。
係数空間コードの個別実行では `TRIANGULAR_CERTIFICATE_DIR` で証明書ディレクトリを変更できる。
詳細は [係数空間の手順](coefficient/README.md) を参照する。

## 目的別の再開先

| コード群 | 主な対象 | 入出力と手順 |
|---|---|---|
| [numerical](numerical/README.md) | 第2〜5章：数値的存在領域、Hilbert・正値錐の恒等式、334重み5複体 | 出力は `data/numerical/` |
| [koszul](koszul/README.md) | 第6・7章：有限 Frobenius 模型、有限重みの完全性、対照テンソル | 入力は `integer_tensors.json`、保存済み証明書は同ディレクトリの `results/` |
| [coefficient](coefficient/README.md) | 第7章：正則開集合、明示族、行列式・Schur・重み8の証明書 | 出力は `data/coefficient/` |
| [enlargement](enlargement/README.md) | 付録A：入射障害、同時拡大、平方零退化と二因子 Tor | 保存済み証明書は同ディレクトリの `results/` |
| [syzygy](syzygy/README.md) | 第8章・付録B：White 曲面、Kronecker 評価、346補助加群・最初の純性 | 出力は `data/syzygy/` |

`build_pdfs.py` は [博士論文主原稿](../papers/triangular-ginzburg.tex) と
[研究ノート](../papers/research-notes.tex) の二文書を、この順で組版する入口である。
博士論文は八章と二付録からなり、研究ノートはその定理番号を外部参照する。

```bash
python code/build_pdfs.py
```

組版依存と実際の組版確認状況はリポジトリの README と検証状態を参照する。

## 証明書を読む際の境界

- 保存された `PASS` は、その入力・基礎体・重み・実装した検査に対する結果である。
  ファイルの存在だけで今回の再実行を意味せず、数学的定理全体の形式検証でもない。
- 有限体上の完全性は、整数複体の合成零と階数比較により標数零へ移せる。
  有限体上の非消滅だけから標数零の非消滅は結論しない。
- 有限重みの消滅は全次数の Ginzburg 正則性ではない。
  全次数の主張には本文の Gröbner 基底、Koszul filtration、helix、または閉性の証明を使う。
- パラメータ族の全点についての主張には、一般点の計算と例外特殊化の処理を区別する。
- コマンドの `>` または `--output` は指定された証明書ファイルを置き換える。
  変更後は入力・基礎体・範囲と本文の主張を照合してから通常コミットで保存する。

[主張台帳](../research/claims.csv) の `status_date` は状態の整理日であり、
全主張の証明をその日に再検証したことを表さない。各行の `proof_status` と検証状態を併読する。
