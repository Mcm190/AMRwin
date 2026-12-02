"""Exercise database setup and report generation with the release BLAST+ tools."""

import csv
import gzip
import io
import os
import queue
import random
import subprocess
import sys
import tarfile
import tempfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from amr_search_gui import SearchWorker, parse_species_hits, rank_species_candidates
from loaders.build_amr_db import ARO_INDEX_NAME, NUCLEOTIDE_MODELS, build_card_db
from sequence_input import sequence_download_url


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


def verify_reports(tsv: Path, xlsx: Path) -> None:
    with tsv.open(encoding='utf-8') as file:
        hits = list(csv.DictReader(file, delimiter='\t'))
    if not any(hit['ARO Accession'] == 'ARO:0000001' and hit['Drug Class'] == 'Test class' for hit in hits):
        raise RuntimeError('Expected the annotated fixture hit')
    workbook = load_workbook(xlsx, read_only=True)
    workbook.close()


def check_species_candidates(work: Path) -> None:
    output = work / 'species.tsv'
    output.write_text(
        'contig\t99.6\t20\t1470\t4000000\t1\t1451\t1451\t0\t2670\tGenus alpha\n'
        'contig\t99.5\t2001\t3500\t4000000\t1500\t1\t1500\t0\t2780\tGenus beta\n'
        'contig\t99.7\t1\t1500\t4000000\t1\t1500\t1500\t0\t2800\tGenus beta\n'
        'contig\t100\t1\t100\t4000000\t1\t100\t1500\t0\t200\tGenus gamma\n',
        encoding='utf-8',
    )
    hits = parse_species_hits(output)
    if [(h['qseqid'], h['species'], h['ref_cov']) for h in hits] != [
        ('contig', 'Genus alpha', 100.0), ('contig', 'Genus beta', 100.0),
    ]:
        raise RuntimeError('Expected a single contig with two comparable 16S candidates')
    if [species for species, _ in rank_species_candidates(hits)] != ['Genus beta', 'Genus alpha']:
        raise RuntimeError('Expected the stronger alignment to rank first when support is tied')

    view = 'https://www.ncbi.nlm.nih.gov/nuccore/TEST123.1?report=fasta'
    expected = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=TEST123.1&rettype=fasta&retmode=text'
    if sequence_download_url(view) != expected:
        raise RuntimeError('Expected NCBI FASTA view to resolve to EFetch')


def check_sequence_link(work: Path, db: Path, query: Path, bin_dir: Path, env: dict) -> None:
    fasta = query.read_bytes()
    seq = fasta.splitlines()[1]
    fastq = gzip.compress(b'\n'.join([b'@read', seq[:200], seq[200:], b'+', b'I' * len(seq), b'']))
    requests = []

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            requests.append(self.path)
            if self.path == '/redirect':
                self.send_response(302)
                self.send_header('Location', '/fasta?format=plain')
                self.end_headers()
                return
            data = fasta if self.path == '/fasta?format=plain' else fastq
            self.send_response(200)
            self.send_header('Content-Length', str(len(data)))
            self.end_headers()
            self.wfile.write(data)

    with ThreadingHTTPServer(('127.0.0.1', 0), Handler) as server:
        host, port = server.server_address
        base = f'http://{host}:{port}'
        threading.Thread(target=server.serve_forever, daemon=True).start()
        try:
            tsv, xlsx = work / 'url.tsv', work / 'url.xlsx'
            subprocess.run([
                sys.executable, ROOT / 'amr_search.py', '--input', f'{base}/redirect',
                '--db', db, '--workers', '2', '--out', tsv, '--xlsx', xlsx,
            ], env=env, cwd=work, check=True)
            verify_reports(tsv, xlsx)

            events = queue.Queue()
            SearchWorker({
                'input': f'{base}/reads', 'db': str(db), 'sp_db': str(db),
                'out': str(work / 'gui.tsv'), 'xlsx': str(work / 'gui.xlsx'),
                'min_identity': 80, 'min_qcovs': 60, 'min_scovs': 80,
                'force_assembly': None, 'evalue': 1e-10, 'workers': 2,
                'blastn_path': str(bin_dir / ('blastn.exe' if os.name == 'nt' else 'blastn')),
            }, events).run()
            messages = {}
            while not events.empty():
                message = events.get_nowait()
                messages[message['kind']] = message
            if 'error' in messages or 'sp_error' in messages:
                raise RuntimeError(messages.get('error') or messages['sp_error'])
            if messages['done']['total'] != 1 or not messages['sp_done']['hits']:
                raise RuntimeError('Expected a hit in both desktop searches from the wrapped FASTQ')
            if requests != ['/redirect', '/fasta?format=plain', '/reads']:
                raise RuntimeError(f'Unexpected sequence requests: {requests}')
            verify_reports(work / 'gui.tsv', work / 'gui.xlsx')
        finally:
            server.shutdown()


def main() -> None:
    bin_dir = ROOT / 'build' / 'bundle' / 'bin'
    env = os.environ.copy()
    env['PATH'] = str(bin_dir) + os.pathsep + env['PATH']
    makeblastdb = bin_dir / ('makeblastdb.exe' if os.name == 'nt' else 'makeblastdb')
    with tempfile.TemporaryDirectory(prefix='AMRWin smoke ') as temp:
        work = Path(temp)
        db = work / 'amr_db'
        tsv, xlsx = work / 'results.tsv', work / 'results.xlsx'
        archive = work / 'fixture.tar.bz2'
        query = work / 'query.fasta'
        write_fixture(archive, query)
        build_card_db(db, url=archive.as_uri(), executable=str(makeblastdb))
        subprocess.run([
            sys.executable, ROOT / 'amr_search.py', '--input', query,
            '--db', db, '--workers', '2', '--out', tsv, '--xlsx', xlsx,
        ], env=env, cwd=work, check=True)
        verify_reports(tsv, xlsx)
        check_sequence_link(work, db, query, bin_dir, env)
        check_species_candidates(work)


if __name__ == '__main__':
    main()
