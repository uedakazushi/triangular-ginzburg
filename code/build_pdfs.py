#!/usr/bin/env python3
"""Build current Japanese LuaLaTeX papers, then externally referencing notes.

Run at the repository root: python code/build_pdfs.py
Select stems if needed: python code/build_pdfs.py triangular-ginzburg
Generated PDFs, SyncTeX, bibliography and logs all stay in ignored build/.
"""
from pathlib import Path
import argparse
import subprocess

ROOT = Path(__file__).resolve().parents[1]
STEMS = ['triangular-ginzburg', 'regular-locus', 'white-surface-syzygies',
         'enlargement-obstructions', 'finite-purity', 'research-notes']

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stems', nargs='*', help='Document stems; default: all six')
    args = parser.parse_args()
    unknown = set(args.stems) - set(STEMS)
    if unknown:
        parser.error('Unknown document(s): ' + ', '.join(sorted(unknown)))
    (ROOT / 'build').mkdir(exist_ok=True)
    for stem in STEMS:
        if args.stems and stem not in args.stems:
            continue
        command = ['latexmk', '-norc', '-r', str(ROOT / '.latexmkrc'),
                   str(ROOT / 'papers' / (stem + '.tex'))]
        proc = subprocess.run(command, cwd=ROOT, text=True,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        log = ROOT / 'build' / (stem + '-build.txt')
        log.write_text(proc.stdout)
        if proc.returncode:
            print(proc.stdout[-6000:])
            raise SystemExit(f'Build failed: {stem}; see {log}')
        print(stem + ': built PDF and SyncTeX', flush=True)

if __name__ == '__main__':
    main()

