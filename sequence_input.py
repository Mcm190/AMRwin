"""Detect and prepare a nucleotide sequence file or HTTP(S) response for BLAST."""

import bz2
import gzip
import io
import lzma
import re
import shutil
import ssl
import urllib.request
from collections.abc import Callable
from contextlib import ExitStack
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from urllib.parse import parse_qs, unquote, urlencode, urlsplit

import certifi
from Bio import SeqIO
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator


EXTENSIONS = {
    'FASTA': ('fa', 'fasta', 'fas', 'fsa', 'fna', 'ffn', 'fnt', 'mfa'),
    'FASTQ': ('fq', 'fastq', 'fastqsanger', 'sanger', 'fastq-sanger', 'fastq-illumina', 'fastq-solexa'),
    'abi': ('ab1', 'abi', 'abif'),
    'sff': ('sff',),
    'genbank': ('gb', 'gbk', 'gbff', 'genbank'),
    'embl': ('embl', 'emb'),
    'gfa1': ('gfa', 'gfa1'),
    'gfa2': ('gfa2',),
    'phd': ('phd', 'phd.1'),
    'SAM': ('sam',),
}
COMPRESSION_EXTENSIONS = ('gz', 'bgz', 'bgzf', 'bz2', 'xz')
COMPRESSION = (
    (b'\x1f\x8b', lambda stream: gzip.GzipFile(fileobj=stream)),
    (b'BZh', bz2.BZ2File),
    (b'\xfd7zXZ\x00', lzma.LZMAFile),
)
FILE_EXTENSIONS = tuple(ext for group in EXTENSIONS.values() for ext in group) + COMPRESSION_EXTENSIONS
SEQUENCE_FILTERS = tuple(
    '*.' + pattern for ext in FILE_EXTENSIONS for pattern in (ext, ext.upper())
)


@dataclass(frozen=True)
class PreparedSequence:
    fasta: Path
    count: int
    longest: int


def remote_input(source: str) -> bool:
    return source.lower().startswith(('https://', 'http://'))


def sequence_download_url(source: str) -> str:
    """Resolve NCBI's nucleotide FASTA view to the plain-text EFetch endpoint."""
    url = urlsplit(source)
    if url.hostname not in ('www.ncbi.nlm.nih.gov', 'ncbi.nlm.nih.gov'):
        return source
    accession = re.fullmatch(r'/nuccore/([A-Za-z0-9_]+(?:\.\d+)?)/?', url.path)
    options = parse_qs(url.query)
    if accession is None or options.get('report') != ['fasta']:
        return source
    params = {'db': 'nuccore', 'id': accession[1], 'rettype': 'fasta', 'retmode': 'text'}
    for view, efetch in [('from', 'seq_start'), ('to', 'seq_stop'), ('strand', 'strand')]:
        if view in options and options[view][0].isdigit():
            params[efetch] = options[view][0]
    return 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?' + urlencode(params)


def input_name(source: str) -> str:
    """Return the file name without including any URL credentials or query parameters."""
    if remote_input(source):
        try:
            path = urlsplit(source).path
        except ValueError:
            return ''
        return unquote(PurePosixPath(path).name) if path and not path.endswith('/') else ''
    return Path(source).name


def report_stem(source: str) -> str:
    name = input_name(source)
    stem, dot, ext = name.rpartition('.')
    if dot and ext.lower() in COMPRESSION_EXTENSIONS:
        name = stem
    if name.lower().endswith('.phd.1'):
        name = name[:-6]
    elif not (remote_input(source) and re.fullmatch(r'[A-Za-z0-9_]+\.\d+', name)):
        name = Path(name).stem
    return re.sub(r'[<>:"/\\|?*\x00-\x1f]', '_', name).strip(' .') or 'sequence'


def detect_format(sample: bytes, name: str) -> str:
    if sample.startswith(b'ABIF'):
        return 'abi'
    if sample.startswith(b'.sff'):
        return 'sff'
    for line in sample.decode('utf-8-sig', errors='replace').splitlines():
        if not line.strip() or line.startswith(('#', ';', '!')):
            continue
        fields = line.split('\t')
        if fields[0] in ('@HD', '@SQ', '@RG', '@PG', '@CO') and len(fields) > 1:
            return 'SAM'
        if line.startswith('>'):
            return 'FASTA'
        if line.startswith('@'):
            return 'FASTQ'
        if line.startswith('LOCUS '):
            return 'genbank'
        if line.startswith('ID '):
            return 'embl'
        if line.startswith('BEGIN_SEQUENCE '):
            return 'phd'
        if len(fields) >= 11 and all(fields[i].isdigit() for i in (1, 3, 4)):
            return 'SAM'
        if fields[0] == 'H' and len(fields) > 1:
            for field in fields[1:]:
                if field.startswith('VN:Z:'):
                    return 'gfa2' if field.startswith('VN:Z:2.') else 'gfa1'
            continue
        if fields[0] == 'S' and len(fields) > 2:
            return 'gfa2' if len(fields) > 3 and fields[2].isdigit() else 'gfa1'
        if fields[0] in ('C', 'L', 'P', 'W', 'E', 'F', 'G', 'J', 'O', 'U') and len(fields) > 1:
            continue
        break

    suffixes = name.lower().split('.')[1:]
    if suffixes and suffixes[-1] in COMPRESSION_EXTENSIONS:
        suffixes.pop()
    suffix = '.'.join(suffixes)
    for fmt, extensions in EXTENSIONS.items():
        if any(suffix == ext or suffix.endswith('.' + ext) for ext in extensions):
            return fmt
    raise ValueError('Could not recognise the input as a supported sequence file. For a URL, use a direct file link.')


def sam_sequences(stream):
    for line in stream:
        if not line.strip() or line.startswith('@'):
            continue
        fields = line.rstrip('\r\n').split('\t')
        if len(fields) < 11:
            raise ValueError('Invalid SAM record. Expected at least 11 tab-separated fields.')
        name, flag, seq = fields[0], int(fields[1]), fields[9]
        # Secondary and supplementary alignments repeat reads.
        if seq != '*' and not flag & 0x900:
            if flag & 0x40:
                name += '/1'
            elif flag & 0x80:
                name += '/2'
            yield name, seq.replace('=', 'N')


def sequence_records(stream, fmt: str):
    if fmt == 'FASTA':
        lines = (line for line in stream if not line.startswith(('#', ';', '!')))
        yield from SimpleFastaParser(lines)
    elif fmt == 'FASTQ':
        for title, seq, _ in FastqGeneralIterator(stream):
            yield title, seq
    elif fmt == 'SAM':
        yield from sam_sequences(stream)
    else:
        for record in SeqIO.parse(stream, fmt):
            if record.seq is not None and record.seq.defined:
                yield record.id, str(record.seq)


def prepare_sequence(source: str, tmp: Path, status: Callable[[str], None] = lambda _: None) -> PreparedSequence:
    """Read the input once and keep a temporary FASTA only when needed."""
    remote = remote_input(source)
    if not remote and '://' in source:
        raise ValueError('Sequence links must start with http:// or https://.')
    with ExitStack() as stack:
        if remote:
            status('Opening sequence link…')
            tls = ssl.create_default_context()
            tls.load_verify_locations(certifi.where())
            response = stack.enter_context(urllib.request.urlopen(sequence_download_url(source), timeout=30, context=tls))
            if not remote_input(response.geturl()):
                raise ValueError('The sequence link redirected outside HTTP or HTTPS.')
            raw = stack.enter_context(io.BufferedReader(response))
        else:
            raw = stack.enter_context(Path(source).open('rb'))

        stream = raw
        prefix = raw.peek(8)
        for signature, decompress in COMPRESSION:
            if prefix.startswith(signature):
                stream = stack.enter_context(io.BufferedReader(decompress(raw)))
                break
        sample = stream.peek(8192)
        if not sample:
            raise ValueError('The sequence file is empty.')
        if re.match(rb'\s*<(?:!doctype|html|head|body)\b', sample, re.IGNORECASE):
            raise ValueError('The link returned a web page. Use a direct link to the sequence file.')
        fmt = detect_format(sample, input_name(source))
        status(f'Reading {fmt.upper()} sequences…')
        plain_fasta = not remote and stream is raw and fmt == 'FASTA' and sample.startswith(b'>')

        if fmt in ('abi', 'sff'):
            if remote or stream is not raw:
                # Binary readers use seek/tell, so stage a seekable copy when necessary.
                binary = stack.enter_context((tmp / 'input.bin').open('w+b'))
                shutil.copyfileobj(stream, binary)
                binary.seek(0)
                stream = binary
        else:
            stream = stack.enter_context(io.TextIOWrapper(stream, encoding='utf-8-sig', errors='replace'))

        fasta = Path(source) if plain_fasta else tmp / 'input.fasta'
        out = None if plain_fasta else stack.enter_context(fasta.open('w', encoding='utf-8', newline='\n'))
        count = longest = 0
        for title, seq in sequence_records(stream, fmt):
            if not seq:
                continue
            if not title.strip():
                raise ValueError('Found a sequence record without an identifier.')
            count += 1
            longest = max(longest, len(seq))
            if out is not None:
                out.write(f'>{title}\n{seq}\n')
            if count % 100_000 == 0:
                status(f'Reading {fmt.upper()} sequences… {count:,} found')
        if remote and response.length not in (None, 0):
            raise ValueError('The sequence transfer ended before the server sent the full file.')
        if not count:
            raise ValueError(f'No sequences with bases were found in the {fmt.upper()} input.')
        return PreparedSequence(fasta, count, longest)
