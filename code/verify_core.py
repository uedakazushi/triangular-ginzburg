#!/usr/bin/env python3
"""Reproduce selected proof certificates without changing tracked data.

Run from any working directory. Full results and command metadata go to
build/checks/. This does not certify every theorem or all-degree regularity.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / 'build' / 'checks'
TASKS = {
    'numerical-identities': ('numerical/verify_numerical_identities.py', []),
    'weight5-334': ('numerical/weight5_complex.py', []),
    'classification-c20': ('numerical/classify_types.py',
                           ['--limit', '20', '--output', str(OUTPUT / 'numerical')]),
    'frobenius-model': ('koszul/verify_frobenius_model.py', ['--sl2']),
    'negative-controls': ('koszul/verify_compressed_koszul.py', ['--negative-controls']),
    'coefficient-determinants': ('coefficient/verify_determinants.py', []),
    'minimal-auxiliaries-346': ('syzygy/verify_minimal_auxiliaries_346.py', []),
    'first-purity-346': ('syzygy/verify_first_purity_346.py', []),
    'kronecker-syzygy': ('syzygy/verify_kronecker_syzygy_cycle.py', []),
    'symmetric-enlargement': ('enlargement/verify_symmetric_enlargement_obstruction.py', []),
    'two-factor-enlargement': ('enlargement/verify_enlargement_two_f.py', []),
    'two-point-enlargement': ('enlargement/verify_two_point_enlargement.py', []),
}


def run_one(name: str) -> dict:
    relative, arguments = TASKS[name]
    script = ROOT / 'code' / relative
    env = os.environ.copy()
    env['TRIANGULAR_CERTIFICATE_DIR'] = str(OUTPUT / 'coefficient')
    command = [sys.executable, str(script), *arguments]
    start = time.monotonic()
    proc = subprocess.run(command, cwd=script.parent, env=env, text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    (OUTPUT / f'{name}.stdout').write_text(proc.stdout, encoding='utf-8')
    (OUTPUT / f'{name}.stderr').write_text(proc.stderr, encoding='utf-8')
    record = {'name': name, 'script': 'code/' + relative,
              'arguments': arguments, 'exit_code': proc.returncode,
              'elapsed_seconds': round(time.monotonic() - start, 2),
              'status': 'PASS' if proc.returncode == 0 else 'FAIL'}
    try:
        result = json.loads(proc.stdout)
    except json.JSONDecodeError:
        result = None
    if isinstance(result, dict):
        (OUTPUT / f'{name}.json').write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
        if result.get('status') == 'FAIL':
            record['status'] = 'FAIL'
    print(f"{name}: {record['status']} ({record['elapsed_seconds']}s)", flush=True)
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--only', nargs='+', choices=list(TASKS))
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    OUTPUT.mkdir(parents=True, exist_ok=True)
    names = args.only or list(TASKS)
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        futures = [executor.submit(run_one, name) for name in names]
        records = [future.result() for future in as_completed(futures)]
    records.sort(key=lambda r: list(TASKS).index(r['name']))
    versions = {name: importlib.metadata.version(name)
                for name in ['sympy', 'python-flint']}
    passed = all(record['status'] == 'PASS' for record in records)
    report = {'status': 'PASS' if passed else 'FAIL',
              'checked_at_utc': datetime.now(timezone.utc).isoformat(),
              'python': platform.python_version(), 'packages': versions,
              'checks': records,
              'scope': 'Selected exact certificates and implementation controls; '
                       'not a proof of all-degree regularity or an audit of every theorem.'}
    (OUTPUT / 'summary.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(f"{report['status']}: {len(records)} checks; build/checks/summary.json")
    raise SystemExit(0 if passed else 1)


if __name__ == '__main__':
    main()
