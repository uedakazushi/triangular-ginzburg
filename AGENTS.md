# triangular-ginzburg の研究・編集指示

2026-12-02 / v1.0

## 最初に読む資料

研究再開時は `00_research_plan.md`、`README.md`、`research/literature-review.md`、
`research/verification.md` を読み、作業対象の原稿と研究ノートを確認する。
研究全体の入口は https://github.com/uedakazushi/research-hub である。
詳細な証明・計算・todo の正本はこのリポジトリの `main` に置く。

## 数学の規約と確実性

- 主対象は標数0の有向三角箙の斉次三次ポテンシャル。Ginzburg 正則性は
  `H^j(Gamma)=0 (j<0)` とする。多項式増大を定義に含めない。
- cohomological degree と内部重みを区別する。生成元の二つの次数は
  通常矢印 `(0,1)`、逆矢印 `(-1,2)`、頂点ループ `(-2,3)`。
- `a>=6` の存在帰結は reduced representative `a<=b<=c, 2c<=ab` に対するもの。
  `C=a^2+b^2+c^2-abc<=0` だけを十分条件にしてはならない。
- 本文に証明があること、今回論理を点検したこと、厳密計算を実行したこと、
  Lean等で形式検証したことを区別する。有限重みの消滅を全次数の正則性に格上げしない。
- 既知結果・既知定理の帰結・新規性候補・仮定付き・証明未完成・予想を区別する。
  新規性は一次資料の具体的な定理と照合し、検索で見つからないことだけで断定しない。
- Markov型の多項式増大分類、原始格子三つ組のgcd/2進条件、Roos型の任意に長い線形分解を
  本研究が初めて証明した結果として扱わない。適用範囲と本研究で加えた部分を明記する。
- `AS-regular` の成長条件は文献ごとに確認する。指数増大の場合は
  Ginzburg正則性または成長条件を課さないホモロジー的性質として正確に記述する。
- 誤りが見つかったら、依存する主張、原稿、要約、方針、研究hubの記述を見直す。

## 現行研究一式

- 主原稿は必ず `papers/triangular-ginzburg.tex` とする。本文のある主原稿を保持し、索引で代用しない。
- 独立した四稿は `papers/regular-locus.tex`、`papers/white-surface-syzygies.tex`、
  `papers/enlargement-obstructions.tex`、`papers/finite-purity.tex`。
  役割はREADMEと研究方針に記載する。定理を無理に一稿へ統合したり本文を複製したりしない。
- 研究ノートは `papers/research-notes.tex`。有用な着想・反例・障害・未完成の写像・具体的入力を
  現在有効な知識として整理し、研究日誌や会話履歴を蓄積しない。
- 原稿は特に指示がなければ日本語LuaLaTeX。著者表示・投稿先・投稿を推測で確定しない。
- 有効な数学的内容と必要な証明を軽量化のために省略しない。旧版を残す代わりに現行稿へ統合する。
- 旧ZIP、旧原稿、旧ノート、ログ、履歴文書、バックアップ、キャッシュ、組版中間物を追跡しない。
  証明書、再取得困難な入力、再現に必要なコードと依存は保持する。

## 保存・GitHub・hub更新

- 通常コミットと `main` への反映は承諾を求めず行う。長時間作業では15〜30分を目安に保存する。
- 他の作業者の変更を保持する。保存直前に最新headを確認する。force pushは禁止。
- GitHub Actionsを追加・起動しない。生成PDF・SyncTeXはGitで追跡しない。
- GitHub移行後はLibraryへの定常的な二重保存・ZIP作成は不要。pushできない場合の緊急保存、
  または明示的に指定された場合だけ用いる。既存Library資料を削除しない。
- 区切りでは本repoの原稿・ノート・方針・README・検証状態を更新して保存し、反映を確認してから
  research-hubの該当項目を更新する。主要到達点、確実性、未解決の核心、次の一手、依存、正本・再開先、
  実際の資料確認日を反映する。詳細todo・証明・作業履歴はhubへ複製しない。
- hubの最新内容とAGENTS.mdを読んで並行変更を保持する。対象repoとhubの保存の成否は別々に確認し、
  hub未反映なら項目と理由を報告する。形式的な書換えや日付だけの更新は不要。
- 共同研究の識別・共有hubへの反映は適用される明示指示に従う。公開repoのread権限だけから
  共同研究者・著者を推測しない。アクセス権限を変更しない。

## 組版・検証

- research-hubの `papers/paper-template.tex`、`papers/README.md`、`.latexmkrc`、
  `.vscode/settings.json`、`.vscode/extensions.json` を参照した構成を維持する。
- rootから `latexmk`、全六文書と外部定理参照の確実な再生成には `python code/build_pdfs.py`。
  主原稿は `papers/`、分割稿はその下、出力PDFとSyncTeXは `build/` に置く。
- 改名・移動時はinput・文献・外部参照・root指定・README・方針・ビルド設定を同時に直す。
- 計算のコマンド・入力・基礎体・証明に対する役割は `research/verification.md` と各コード群のREADMEに記す。
  生成、証明点検、計算、組版、表示確認、GitHub反映、hub更新を別の状態として報告する。

