"""Exercise database setup and report generation with the release BLAST+ tools."""

import csv
import io
import os
import random
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from loaders.build_amr_db import ARO_INDEX_NAME, NUCLEOTIDE_MODELS, build_card_db


def write_fixture(archive: Path, query: Path) -> None:
    """Keep the build check independent of the upstream download service."""
    rng = random.Random(42)
    sequences = [''.join(rng.choices('ACGT', k=420)) for _ in range(2)]
    query.write_text(f'>test_read\n{sequences[0]}\n', encoding='utf-8')
    members = {
        NUCLEOTIDE_MODELS['homolog']: f'>fixture|ARO:0000001\n{sequences[0]}\n',
        NUCLEOTIDE_MODELS['variant']: f'>fixture|ARO:0000002\n{sequences[1]}\n',
        ARO_INDEX_NAME: 'ARO Accession\tARO Name\tDrug Class\nARO:0000001\tTest reference\tTest class\n',
        'card.json': '{"_version":"test"}',
    }
    with tarfile.open(archive, 'w:bz2') as file:
        for name, value in members.items():
            data = value.encode('utf-8')
            member = tarfile.TarInfo(name)
            member.size = len(data)
            file.addfile(member, io.BytesIO(data))


def main() -> None:
    bin_dir = ROOT / 'build' / 'bundle' / 'bin'
    env = os.environ.copy()
    env['PATH'] = str(bin_dir) + os.pathsep + env['PATH']
    makeblastdb = bin_dir / ('makeblastdb.exe' if os.name == 'nt' else 'makeblastdb')
    with tempfile.TemporaryDirectory(prefix='AMRWin smoke ') as temp:
        work = Path(temp)
        db = work / 'amr_db'
        tsv = work / 'results.tsv'
        xlsx = work / 'results.xlsx'
        archive = work / 'fixture.tar.bz2'
        query = work / 'query.fasta'
        write_fixture(archive, query)
        build_card_db(db, url=archive.as_uri(), executable=str(makeblastdb))
        subprocess.run([
            sys.executable, ROOT / 'amr_search.py', '--input', query,
            '--db', db, '--workers', '2', '--out', tsv, '--xlsx', xlsx,
        ], env=env, cwd=work, check=True)
        with tsv.open(encoding='utf-8') as file:
            hits = list(csv.DictReader(file, delimiter='\t'))
        if not any(hit['ARO Accession'] == 'ARO:0000001' and hit['Drug Class'] == 'Test class' for hit in hits):
            raise RuntimeError('Expected the annotated fixture hit')
        workbook = load_workbook(xlsx, read_only=True)
        workbook.close()


if __name__ == '__main__':
    main()
