# Run from the repository root; only main documents live directly in papers/.
# The list fixes the order required by the research notes' external references.
@default_files = ('papers/triangular-ginzburg.tex',
 'papers/regular-locus.tex', 'papers/white-surface-syzygies.tex',
 'papers/enlargement-obstructions.tex', 'papers/finite-purity.tex',
 'papers/research-notes.tex');
$do_cd = 1;
$pdf_mode = 4;
$lualatex = 'lualatex -synctex=1 -interaction=nonstopmode -halt-on-error -file-line-error %O %S';
$bibtex_use = 2;
$out_dir = '../build';

