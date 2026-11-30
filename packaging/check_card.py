"""Smoke-test the CARD download and report generation using the release BLAST+ tools."""

import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    env = os.environ.copy()
    env['PATH'] = str(ROOT / 'build' / 'bundle' / 'bin') + os.pathsep + env['PATH']
    with tempfile.TemporaryDirectory(prefix='AMRWin smoke ') as temp:
        work = Path(temp)
        db = work / 'amr_db'
        tsv = work / 'results.tsv'
        xlsx = work / 'results.xlsx'
        subprocess.run([
            sys.executable, ROOT / 'loaders' / 'build_amr_db.py', '--out', db,
        ], env=env, cwd=work, check=True)
        subprocess.run([
            sys.executable, ROOT / 'amr_search.py', '--input', ROOT / 'test_samples.fasta',
            '--db', db, '--workers', '2', '--out', tsv, '--xlsx', xlsx,
        ], env=env, cwd=work, check=True)
        with tsv.open(encoding='utf-8') as file:
            hits = list(csv.DictReader(file, delimiter='\t'))
        if not any(hit['ARO Accession'].startswith('ARO:') and hit['Drug Class'] != '—' for hit in hits):
            raise RuntimeError('Expected at least one annotated CARD hit')
        workbook = load_workbook(xlsx, read_only=True)
        workbook.close()


if __name__ == '__main__':
    main()
