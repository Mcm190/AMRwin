"""Stage native BLAST+ tools and the NCBI 16S database for PyInstaller."""

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
DOWNLOADS = ROOT / 'build' / 'downloads'
BUNDLE = ROOT / 'build' / 'bundle'
NCBI = 'https://ftp.ncbi.nlm.nih.gov/blast'
BLAST_VERSION = '2.17.0'
BLAST_SHA256 = {
    'linux': '3888112d8207831aa47371d93583c601f058f88b5db22dc782438b039a3a411b',
    'win64': 'ccde8788641e8f4137536aaadedfeac2f3599dbbc6166e701b5d89d19fa79038',
}
SPECIES_PREFIX = '16S_ribosomal_RNA'
# BLAST+ 2.17 is built with a toolset whose std::mutex needs msvcp140 14.40 or newer.
# Windows loads DLLs from the executable's folder first, so a copy beside the tools
# stops an older system-wide runtime from crashing them.
VC_RUNTIME = ('msvcp140.dll', 'vcruntime140.dll', 'vcruntime140_1.dll')
MIN_VC_RUNTIME = (14, 40)


def download(url: str, sha256: str | None = None, *, refresh: bool = False) -> Path:
    DOWNLOADS.mkdir(parents=True, exist_ok=True)
    archive = DOWNLOADS / url.rsplit('/', 1)[1]
    if refresh or not archive.is_file():
        partial = archive.with_suffix('.part')
        subprocess.run([
            'curl.exe' if os.name == 'nt' else 'curl', '--fail', '--silent', '--show-error',
            '--location', '--retry', '3', '--max-time', '240', '--output', str(partial), url,
        ], check=True)
        partial.replace(archive)
    if sha256:
        digest = hashlib.sha256()
        with archive.open('rb') as file:
            for block in iter(lambda: file.read(1 << 20), b''):
                digest.update(block)
        if digest.hexdigest() != sha256:
            archive.unlink()
            raise ValueError(f'SHA-256 checksum mismatch for {archive.name}')
    return archive


def copy_member(archive: tarfile.TarFile, member: tarfile.TarInfo, target: Path) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    with archive.extractfile(member) as source, target.open('wb') as dest:
        shutil.copyfileobj(source, dest)
    target.chmod(member.mode & 0o777)


def file_version(path: Path) -> tuple[int, int]:
    script = (f"$v = (Get-Item -LiteralPath '{path}' -ErrorAction Stop).VersionInfo; "
              "'{0}.{1}' -f $v.FileMajorPart, $v.FileMinorPart")
    output = subprocess.check_output(['powershell', '-NoProfile', '-Command', script], text=True)
    major, minor = output.strip().split('.')
    return int(major), int(minor)


def stage_vc_runtime(bin_dir: Path) -> None:
    system = Path(os.environ['SystemRoot']) / 'System32'
    for name in VC_RUNTIME:
        source = system / name
        version = file_version(source)
        if version < MIN_VC_RUNTIME:
            raise SystemExit(
                f'{source} is version {version[0]}.{version[1]}. Install the latest Microsoft Visual C++ '
                f'Redistributable (x64), which provides {MIN_VC_RUNTIME[0]}.{MIN_VC_RUNTIME[1]} or newer.'
            )
        shutil.copy2(source, bin_dir / name)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local', action='store_true', help='Fetch current CARD and 16S for a local build')
    args = parser.parse_args()
    platform = 'win64' if os.name == 'nt' else 'linux'
    suffix = '.exe' if platform == 'win64' else ''
    tools = {f'{name}{suffix}' for name in ('blastdbcmd', 'blastn', 'makeblastdb')}
    blast_archive = download(
        f'{NCBI}/executables/blast+/{BLAST_VERSION}/ncbi-blast-{BLAST_VERSION}+-x64-{platform}.tar.gz',
        BLAST_SHA256[platform],
    )
    species_archive = download(f'{NCBI}/db/{SPECIES_PREFIX}.tar.gz', refresh=args.local)
    shutil.rmtree(BUNDLE, ignore_errors=True)
    with tarfile.open(blast_archive, 'r|gz') as archive:
        for member in archive:
            path = PurePosixPath(member.name)
            if not member.isfile():
                continue
            if path.parent.name == 'bin' and (path.name in tools or path.suffix == '.dll'):
                copy_member(archive, member, BUNDLE / 'bin' / path.name)
            elif path.name == 'LICENSE':
                copy_member(archive, member, BUNDLE / 'licenses' / 'NCBI-BLAST-LICENSE.txt')
    if platform == 'win64':
        stage_vc_runtime(BUNDLE / 'bin')
    with tarfile.open(species_archive, 'r|gz') as archive:
        for member in archive:
            name = PurePosixPath(member.name).name
            if member.isfile() and name.startswith(f'{SPECIES_PREFIX}.n'):
                copy_member(archive, member, BUNDLE / 'species_db' / name)
    blastdbcmd = BUNDLE / 'bin' / f'blastdbcmd{suffix}'
    species_db = BUNDLE / 'species_db' / SPECIES_PREFIX
    info = subprocess.check_output([blastdbcmd, '-db', f'"{species_db}"', '-info'], text=True)
    print(info, end='')
    date = next(line.split('Longest sequence:', 1)[0].removeprefix('Date: ').strip()
                for line in info.splitlines() if line.startswith('Date: '))
    species_db.with_name(f'{SPECIES_PREFIX}_version.txt').write_text(f'{date}\n', encoding='utf-8')
    for name in tools:
        subprocess.run([BUNDLE / 'bin' / name, '-version'], check=True)
    if args.local:
        env = os.environ.copy()
        env['PATH'] = str(BUNDLE / 'bin') + os.pathsep + env['PATH']
        card_db = BUNDLE / 'card_db' / 'amr_db'
        subprocess.run([
            sys.executable, ROOT / 'loaders' / 'build_amr_db.py', '--latest', '--out', card_db,
        ], env=env, check=True)
        card_db.with_name('amr_db_sequences.fna').unlink()


if __name__ == '__main__':
    main()
