"""Download CARD and build a nucleotide BLAST database for AMR gene detection.

Downloads the latest CARD broadstreet release, extracts nucleotide FASTA files
for homolog and variant resistance models, concatenates them, and runs makeblastdb.
The ARO index (gene name, drug class, resistance mechanism) is saved alongside the
database for use by amr_search.py.

Usage:
    python loaders/build_amr_db.py --out amr_db
    python loaders/build_amr_db.py --out amr_db --models homolog          # acquired genes only
    python loaders/build_amr_db.py --out amr_db --dry-run
"""

import argparse
import io
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
from pathlib import Path

CARD_URL = 'https://card.mcmaster.ca/latest/data'

# FASTA files inside the CARD tarball to include in the DB
NUCLEOTIDE_MODELS = {
    'homolog':       'nucleotide_fasta_protein_homolog_model.fasta',
    'variant':       'nucleotide_fasta_protein_variant_model.fasta',
    'overexpression':'nucleotide_fasta_protein_overexpression_model.fasta',
}

ARO_INDEX_NAME = 'aro_index.tsv'


def download_card(dest: Path) -> Path:
    print(f"Downloading latest CARD release from {CARD_URL} …")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(CARD_URL, timeout=120) as r:
                total = int(r.headers.get('Content-Length', 0))
                downloaded = 0
                buf = io.BytesIO()
                chunk = 1 << 20  # 1 MB
                while True:
                    block = r.read(chunk)
                    if not block:
                        break
                    buf.write(block)
                    downloaded += len(block)
                    if total:
                        pct = 100 * downloaded / total
                        mb  = downloaded / (1 << 20)
                        print(f"  {mb:.1f} MB / {total / (1 << 20):.1f} MB  ({pct:.0f}%)",
                              end='\r', flush=True)
            print()
            tarball = dest / 'card-data.tar.bz2'
            tarball.write_bytes(buf.getvalue())
            return tarball
        except Exception as e:
            if attempt == 4:
                print(f"\nFailed to download CARD after 5 attempts: {e}", file=sys.stderr)
                raise
            delay = 2 ** (attempt + 1)
            print(f"\n  Download failed ({e}), retrying in {delay}s… ({attempt+1}/5)", flush=True)
            time.sleep(delay)


def extract_card(tarball: Path, models: list[str], out_fasta: Path, aro_index_out: Path) -> None:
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
    if ARO_INDEX_NAME in missing:
        print(f"WARNING: {ARO_INDEX_NAME} not found in tarball — annotation will be unavailable",
              file=sys.stderr)
        missing.discard(ARO_INDEX_NAME)
    if missing:
        print(f"WARNING: FASTA files not found in tarball: {missing}", file=sys.stderr)


def makeblastdb(fasta: Path, out: Path) -> None:
    cmd = [
        'makeblastdb', '-in', str(fasta), '-dbtype', 'nucl',
        '-out', str(out),
        '-title', 'CARD_AMR_genes',
    ]
    print(f"\nBuilding BLAST DB: {' '.join(cmd)}")
    subprocess.run(cmd, check=True)
    print(f"BLAST DB ready at: {out}*")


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
    ap.add_argument('--dry-run', action='store_true',
                    help='Show what would be downloaded/built, then exit')
    args = ap.parse_args()

    models = [m.strip() for m in args.models.split(',') if m.strip()]
    bad = [m for m in models if m not in NUCLEOTIDE_MODELS]
    if bad:
        print(f"Unknown model type(s): {bad}. Choose from: {list(NUCLEOTIDE_MODELS)}", file=sys.stderr)
        sys.exit(1)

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
        makeblastdb(Path(args.fasta), out)
        return

    with tempfile.TemporaryDirectory(prefix='card_download_') as tmp_str:
        tmp = Path(tmp_str)
        tarball = download_card(tmp)
        extract_card(tarball, models, out_fasta, aro_index)

    seq_count = sum(1 for line in open(out_fasta) if line.startswith('>'))
    print(f"\n{seq_count:,} sequences written to {out_fasta}")
    makeblastdb(out_fasta, out)


if __name__ == '__main__':
    main()
