"""Download CARD and build a nucleotide BLAST database for AMR gene detection.

Downloads the CARD Broad Street release, extracts nucleotide FASTA files
for homolog and variant resistance models, concatenates them, and runs makeblastdb.
The ARO index (gene name, drug class, resistance mechanism) is saved alongside the
database for use by amr_search.py.

Usage:
    python loaders/build_amr_db.py --out amr_db
    python loaders/build_amr_db.py --out amr_db --models homolog          # acquired genes only
    python loaders/build_amr_db.py --out amr_db --dry-run
"""

import argparse
import hashlib
import json
import re
import shutil
import ssl
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
from collections.abc import Callable
from pathlib import Path

try:
    import certifi
except ImportError:
    certifi = None

CARD_VERSION = '4.0.2'
CARD_URL = f'https://card.mcmaster.ca/download/0/broadstreet-v{CARD_VERSION}.tar.bz2'
CARD_SHA256 = '94b89501fc26daafbe65e4151c17a8b007dc1272c4f8201737e44e44cdd4c065'
CARD_LATEST_URL = 'https://card.mcmaster.ca/latest/data'
CARD_DOWNLOADS_URL = 'https://card.mcmaster.ca/download'
DEFAULT_MODELS = ('homolog', 'variant')

# FASTA files inside the CARD tarball to include in the DB
NUCLEOTIDE_MODELS = {
    'homolog':       'nucleotide_fasta_protein_homolog_model.fasta',
    'variant':       'nucleotide_fasta_protein_variant_model.fasta',
    'overexpression':'nucleotide_fasta_protein_overexpression_model.fasta',
}

ARO_INDEX_NAME = 'aro_index.tsv'
ProgressCallback = Callable[[int | None, str], None]


def card_version_key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split('.'))


def latest_card_version() -> str:
    """Read the versioned Broad Street links from the official release listing."""
    tls = ssl.create_default_context()
    if certifi is not None:
        tls.load_verify_locations(certifi.where())
    with urllib.request.urlopen(CARD_DOWNLOADS_URL, timeout=10, context=tls) as response:
        page = response.read(2 * 1024 * 1024).decode('utf-8', errors='replace')
    versions = re.findall(
        r'''href\s*=\s*["'](?:https://card\.mcmaster\.ca)?/download/\d+/broadstreet-v(\d+\.\d+\.\d+)\.tar\.bz2["']''',
        page,
        re.IGNORECASE,
    )
    if not versions:
        raise ValueError('The CARD download page did not list a versioned Broad Street release.')
    return max(versions, key=card_version_key)


def card_version_status(db: Path | None, latest: str) -> str:
    if db is None:
        return f'Latest CARD is {latest}. Select or set up an AMR database to compare.'
    try:
        installed = db.with_name(f'{db.name}_version.txt').read_text(encoding='utf-8').strip()
    except (OSError, ValueError):
        installed = ''
    if not re.fullmatch(r'\d+\.\d+\.\d+', installed):
        return f'Latest CARD is {latest}. The selected database has no recognised CARD version.'
    if card_version_key(installed) < card_version_key(latest):
        return f'CARD {installed} selected. Version {latest} is available.'
    if installed == latest:
        return f'CARD {installed} is up to date.'
    return f'CARD {installed} selected. McMaster lists {latest} as the latest public release.'


def download_card(dest: Path, url: str, progress: ProgressCallback | None = None) -> Path:
    print(f'Downloading CARD from {url}', flush=True)
    tarball = dest / 'card-data.tar.bz2'
    tls = ssl.create_default_context()
    if certifi is not None:
        tls.load_verify_locations(certifi.where())
    for attempt in range(5):
        message = 'Downloading CARD…' if attempt == 0 else f'Retrying CARD download ({attempt + 1}/5)…'
        if progress:
            progress(None, message)
        try:
            with urllib.request.urlopen(url, timeout=30, context=tls) as response, tarball.open('wb') as file:
                total = int(response.headers.get('Content-Length', 0))
                downloaded = 0
                last_value = -1
                while block := response.read(64 * 1024):
                    file.write(block)
                    downloaded += len(block)
                    if progress and total:
                        value = min(75, 75 * downloaded // total)
                        if value != last_value:
                            progress(value, message)
                            last_value = value
            break
        except OSError as e:
            if attempt == 4:
                raise
            delay = 2 ** (attempt + 1)
            print(f'Download failed ({e}), retrying in {delay}s', flush=True)
            time.sleep(delay)
    if url == CARD_URL and hashlib.sha256(tarball.read_bytes()).hexdigest() != CARD_SHA256:
        raise ValueError(f'CARD {CARD_VERSION} download failed checksum verification')
    return tarball


def extract_card(tarball: Path, models: tuple[str, ...], out_fasta: Path, aro_index_out: Path) -> None:
    targets = {NUCLEOTIDE_MODELS[m] for m in models} | {ARO_INDEX_NAME}
    found   = set()

    print(f"Extracting {', '.join(sorted(targets))} from tarball …")
    with tarfile.open(tarball, 'r:bz2') as tf:
        with open(out_fasta, 'wb') as fasta_out:
            for member in tf.getmembers():
                name = Path(member.name).name
                if name in targets:
                    f = tf.extractfile(member)
                    if f is None:
                        continue
                    if name == ARO_INDEX_NAME:
                        aro_index_out.write_bytes(f.read())
                    else:
                        shutil.copyfileobj(f, fasta_out, length=1 << 20)
                    found.add(name)
                    print(f"  extracted: {name}")

    missing = targets - found
    if missing:
        raise ValueError(f'Missing CARD archive files: {", ".join(sorted(missing))}')


def card_archive_version(tarball: Path) -> str:
    with tarfile.open(tarball, 'r:bz2') as archive:
        member = next(m for m in archive if Path(m.name).name == 'card.json')
        with archive.extractfile(member) as file:
            return json.load(file)['_version']


def makeblastdb(fasta: Path, out: Path, executable: str = 'makeblastdb',
                env: dict[str, str] | None = None) -> None:
    fasta = fasta.resolve()
    out = out.resolve()
    # BLAST interprets spaces in -in as separators between input files.
    infile = fasta.name if fasta.parent == out.parent else str(fasta)
    if any(char.isspace() for char in infile):
        infile = f'"{infile}"'
    cmd = [
        executable, '-in', infile, '-dbtype', 'nucl',
        '-out', out.name,
        '-title', 'CARD_AMR_genes',
    ]
    print(f'Building BLAST DB at {out}', flush=True)
    result = subprocess.run(
        cmd, cwd=out.parent, env=env, capture_output=True, text=True, errors='replace',
        creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0,
    )
    if result.returncode:
        # BLAST+ can finish writing the DB, then fail its reopen check on a spaced path.
        if 'No alias or index file found' not in result.stderr or not any(c.isspace() for c in str(out)):
            raise RuntimeError(result.stderr.strip() or result.stdout.strip())
        dbcmd = Path(executable).with_name('blastdbcmd' + Path(executable).suffix)
        subprocess.run([dbcmd, '-db', f'"{out}"', '-info'], env=env, check=True,
                       capture_output=True, creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0)
    print(result.stdout, end='')
    print(f"BLAST DB ready at: {out}*")


def build_card_db(out: Path, *, models: tuple[str, ...] = DEFAULT_MODELS,
                  url: str = CARD_URL, executable: str = 'makeblastdb',
                  env: dict[str, str] | None = None, progress: ProgressCallback | None = None) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='card_', dir=out.parent) as tmp:
        stage = Path(tmp)
        stage_out = stage / out.name
        fasta = stage / f'{out.name}_sequences.fna'
        index = stage / f'{out.name}_aro_index.tsv'
        tarball = download_card(stage, url, progress)
        if progress:
            progress(80, 'Preparing CARD reference files and ARO index…')
        extract_card(tarball, models, fasta, index)
        with fasta.open(encoding='utf-8') as file:
            seq_count = sum(line.startswith('>') for line in file)
        print(f'{seq_count:,} CARD reference sequences', flush=True)
        if progress:
            progress(90, 'Building the AMR database…')
        makeblastdb(fasta, stage_out, executable, env)
        version = CARD_VERSION if url == CARD_URL else card_archive_version(tarball)
        (stage / f'{out.name}_version.txt').write_text(f'{version}\n', encoding='utf-8')
        tarball.unlink()
        for file in stage.iterdir():
            file.replace(out.parent / file.name)


def main():
    ap = argparse.ArgumentParser(description='Build CARD AMR BLAST database')
    ap.add_argument('--out', default='amr_db',
                    help='Output BLAST DB path prefix (default: amr_db)')
    ap.add_argument('--models', default='homolog,variant',
                    help='Comma-separated CARD model types to include: '
                         'homolog, variant, overexpression (default: homolog,variant). '
                         'homolog = acquired resistance genes (ESBLs, carbapenemases, etc). '
                         'variant = chromosomal mutations (gyrA, parC, etc).')
    ap.add_argument('--fasta', default=None,
                    help='Skip download and use this already-extracted FASTA file')
    ap.add_argument('--latest', action='store_true',
                    help=f'Download the current CARD release (default: CARD {CARD_VERSION})')
    ap.add_argument('--dry-run', action='store_true',
                    help='Show what would be downloaded/built, then exit')
    args = ap.parse_args()

    models = tuple(dict.fromkeys(m.strip() for m in args.models.split(',') if m.strip()))
    bad = [m for m in models if m not in NUCLEOTIDE_MODELS]
    if bad:
        print(f"Unknown model type(s): {bad}. Choose from: {list(NUCLEOTIDE_MODELS)}", file=sys.stderr)
        sys.exit(1)
    if not models and not args.fasta:
        ap.error('--models must contain at least one model')

    out       = Path(args.out)
    out_fasta = Path(str(out) + '_sequences.fna')
    aro_index = Path(str(out) + '_aro_index.tsv')

    print(f"Models to include: {models}")
    print(f"Output DB prefix:  {out}")
    print(f"Sequences FASTA:   {out_fasta}")
    print(f"ARO index:         {aro_index}")

    if args.dry_run:
        print("\n--dry-run set, exiting.")
        return

    if args.fasta:
        out.parent.mkdir(parents=True, exist_ok=True)
        makeblastdb(Path(args.fasta), out)
        return

    build_card_db(out, models=models, url=CARD_LATEST_URL if args.latest else CARD_URL)


if __name__ == '__main__':
    main()
