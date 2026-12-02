# 有限 Frobenius 模型と有限重みの証明書

2026-12-03 / v2.0

博士論文の [第6章](../../papers/chapters/06-frobenius.tex) の有限 Frobenius 模型・二次性と、
[第7章](../../papers/chapters/07-regular-locus.tex) の二元形式族、
研究ノートの有限重み消滅・cut の最初の二冪を再現する。
`results/` は保存済み証明書である。どのコマンドをいつ再実行したかは
[検証状態](../../research/verification.md) に記し、保存された `PASS` と区別する。

## 環境・入力

Python 3.11 以上、SymPy、python-flint を使用する。依存の版はルートの `requirements.txt` にある。
整数係数は `code/koszul/integer_tensors.json` に固定しており、スクリプトは自分の場所から読み込む。
外部サービス・ネットワーク・過去の原資料は実行時に必要ない。
以下はリポジトリ直下からの実行例である。

## 模型と対照例

```bash
python code/koszul/verify_frobenius_model.py --sl2 > code/koszul/results/frobenius.json
python code/koszul/verify_compressed_koszul.py --negative-controls > code/koszul/results/negative_controls.json
```

Frobenius 模型の検査対象は、指定例の積表・bar の符号・二次性と、有理商空間による
二つの SL2 同変346テンソルの対照例である。全テンソルに対する bar–cobar の同定は本文の証明に基づく。
`negative-controls` は既知の欠陥を検出できるかを調べる実装検査である。

## 有限重み消滅

```bash
python code/koszul/verify_compressed_koszul.py --type 3,4,6 --weight 8 --output code/koszul/results/compressed_346.json
python code/koszul/verify_compressed_koszul.py --type 4,4,7 --weight 6 --output code/koszul/results/compressed_447.json
python code/koszul/verify_compressed_koszul.py --type 3,5,6 --weight 5 --output code/koszul/results/compressed_356.json
```

既定では三つの頂点単純加群を全て検査する。素数は `1000003`。
保存済みの三証明書が対象とする上限は順に重み8・6・5である。
346の重み8は、この三つの中で最も大きい行列を使う。stderr の進捗表示は証明書の一部ではない。
重みは内部次数であり、コホモロジー次数と混同しない。

## 補助検証

```bash
python code/koszul/verify_low_weight.py --max-weight 5 --types 3,4,6 4,4,7 3,5,6
python code/koszul/verify_p1_family.py
```

前者は Ginzburg 複体を直接列挙する独立な手続きであり、圧縮手続きより大きい行列を作る。
後者は二元形式族の `n,m=2,3,4` の九例を有理数で計算する。
一般の `n,m` の定理は本文の係数配列の証明を使う。

## 結論の範囲と依存

有限体上の完全性は、整数複体の合成零と階数不等式により標数零へ移る。
有限体上での非消滅だけでは標数零での非消滅は従わない。
圧縮証明書の成功は指定した重み以下の負コホモロジー消滅を支え、全次数の正則性を結論しない。

- `verify_compressed_koszul.py` → `verify_low_weight.py` → `integer_tensors.json`
- `verify_frobenius_model.py --sl2` → `path_quotients.py`
- `verify_p1_family.py` → `path_quotients.py`

`path_quotients.py` は有理数または有限体上の道空間商を計算する共通モジュールである。
