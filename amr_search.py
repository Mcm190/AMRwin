"""Search FASTA or FASTQ reads against the CARD AMR BLAST database.

Runs blastn, annotates hits against the CARD ARO index (gene name, drug class,
resistance mechanism, AMR gene family), and writes a results table.

Usage:
    python amr_search.py --input reads.fasta --db amr_db
    python amr_search.py --input reads.fastq --db amr_db --out results.tsv
    python amr_search.py --input sanger.ab1  --db amr_db --min-identity 90
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
import textwrap
import threading
import time
from pathlib import Path
from collections import Counter

from rich.console import Console
from rich.table import Table
from rich.panel import Panel
from rich.progress import (
    Progress, SpinnerColumn, BarColumn, TextColumn,
    TimeElapsedColumn, MofNCompleteColumn,
)
from rich import box
from rich.text import Text
from rich.columns import Columns
from rich.padding import Padding

console = Console()

# ---------------------------------------------------------------------------
# Clinical priority (lower = more dangerous / higher concern)
# ---------------------------------------------------------------------------
CLINICAL_PRIORITY: list[tuple[str, int]] = [
    ('carbapenem',      1),
    ('colistin',        1),
    ('polymyxin',       1),
    ('glycopeptide',    2),
    ('vancomycin',      2),
    ('oxazolidinone',   2),
    ('fluoroquinolone', 3),
    ('quinolone',       3),
    ('cephalosporin',   4),
    ('beta-lactam',     4),
    ('penicillin',      4),
    ('monobactam',      4),
    ('aminoglycoside',  5),
    ('macrolide',       6),
    ('tetracycline',    6),
    ('rifamycin',       7),
    ('peptide',         7),
    ('sulfonamide',     8),
    ('trimethoprim',    8),
    ('chloramphenicol', 9),
    ('lincosamide',     9),
    ('streptogramin',   9),
]

# Excel fill colours (hex) per clinical priority tier
TIER_BG: dict[int, str] = {
    1: 'FF4444',   # bright red   – last-resort antibiotics
    2: 'FF8C00',   # dark orange  – critical Gram+ coverage
    3: 'FFB300',   # amber        – broad fluoroquinolone resistance
    4: 'FFD966',   # yellow       – beta-lactams
    5: 'A9C95D',   # yellow-green – aminoglycosides
    6: '6FCF97',   # green        – macrolide / tetracycline
    7: '56CCF2',   # light blue   – rifamycin / peptide
    8: '9B51E0',   # purple       – sulfa / trimethoprim
    9: 'BDBDBD',   # grey         – other
}
TIER_FONT_DARK = {1, 2}   # tiers that need dark (black) text for contrast on bright bg

BLAST_FIELDS = [
    'qseqid', 'sseqid', 'pident', 'length',
    'qlen', 'slen', 'qcovs', 'evalue', 'bitscore',
]

DEFAULT_IDENTITY = 80.0
DEFAULT_QCOVS    = 60.0
DEFAULT_SCOVS    = 80.0   # subject (gene) coverage used in assembly mode
DEFAULT_EVALUE   = 1e-10
DEFAULT_WORKERS  = os.cpu_count() or 4

# Sequences longer than this are treated as assembly contigs, not reads.
ASSEMBLY_SEQ_LEN_THRESHOLD = 10_000

# Color per drug class keyword (first match wins)
DRUG_COLORS = [
    ('carbapenem',     'bright_red'),
    ('beta-lactam',    'red'),
    ('colistin',       'bright_red'),
    ('polymyxin',      'bright_red'),
    ('glycopeptide',   'magenta'),
    ('vancomycin',     'magenta'),
    ('fluoroquinolone','yellow'),
    ('quinolone',      'yellow'),
    ('aminoglycoside', 'bright_yellow'),
    ('tetracycline',   'green'),
    ('macrolide',      'cyan'),
    ('rifamycin',      'bright_cyan'),
    ('sulfonamide',    'blue'),
    ('trimethoprim',   'blue'),
    ('chloramphenicol','bright_magenta'),
    ('lincosamide',    'bright_blue'),
]


def drug_color(drug_class: str) -> str:
    dc = drug_class.lower()
    for keyword, color in DRUG_COLORS:
        if keyword in dc:
            return color
    return 'white'


def identity_color(pct: float) -> str:
    if pct >= 99:
        return 'bright_green'
    if pct >= 95:
        return 'green'
    if pct >= 90:
        return 'yellow'
    return 'red'


def load_aro_index(tsv_path: Path) -> dict[str, dict]:
    index = {}
    if not tsv_path.exists():
        return index
    with open(tsv_path, newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            aro = row.get('ARO Accession', '').strip()
            if aro:
                index[aro] = row
                index[aro.lstrip('ARO:').lstrip('0') or '0'] = row
    return index


def parse_aro_from_sseqid(sseqid: str) -> str:
    for part in sseqid.split('|'):
        if part.startswith('ARO:'):
            return part
    return ''


def count_fastq_reads(path: Path) -> int:
    """Count reads by counting lines and dividing by 4."""
    with open(path, 'rb') as f:
        return sum(1 for _ in f) // 4


def fastq_to_fasta(fastq_path: Path, fasta_path: Path, total: int) -> int:
    count = 0
    with Progress(
        SpinnerColumn(),
        TextColumn("[bold cyan]Converting FASTQ → FASTA"),
        BarColumn(bar_width=40),
        MofNCompleteColumn(),
        TextColumn("[progress.percentage]{task.percentage:>3.0f}%"),
        TimeElapsedColumn(),
        console=console,
    ) as progress:
        task = progress.add_task("convert", total=total)
        with open(fastq_path) as fq, open(fasta_path, 'w') as fa:
            while True:
                header = fq.readline()
                if not header:
                    break
                seq = fq.readline().rstrip()
                fq.readline()
                fq.readline()
                fa.write(f">{header[1:]}{seq}\n")
                count += 1
                progress.advance(task)
    return count


def ab1_to_fasta(ab1_path: Path, fasta_path: Path) -> int:
    try:
        from Bio import SeqIO
    except ImportError:
        console.print("[red]BioPython required for .ab1 input: pip install biopython[/red]")
        sys.exit(1)
    count = 0
    with open(fasta_path, 'w') as out:
        for rec in SeqIO.parse(str(ab1_path), 'abi'):
            out.write(f">{rec.id}\n{rec.seq}\n")
            count += 1
    return count


def prepare_fasta(input_path: Path, tmp_dir: Path) -> tuple[Path, int]:
    suffix = input_path.suffix.lower()
    if suffix in ('.fq', '.fastq', '.fastqsanger', '.sanger'):
        fasta = tmp_dir / 'input.fasta'
        with console.status("[cyan]Counting reads…"):
            total = count_fastq_reads(input_path)
        count = fastq_to_fasta(input_path, fasta, total)
        return fasta, count
    if suffix == '.ab1':
        fasta = tmp_dir / 'input.fasta'
        with console.status("[cyan]Reading Sanger trace…"):
            count = ab1_to_fasta(input_path, fasta)
        return fasta, count
    # FASTA
    with console.status("[cyan]Counting sequences…"):
        count = sum(1 for line in open(input_path) if line.startswith('>'))
    return input_path, count


def max_seq_len(fasta: Path) -> int:
    """Return the length of the longest sequence in a FASTA file."""
    max_len = cur_len = 0
    with open(fasta) as f:
        for line in f:
            if line.startswith('>'):
                max_len = max(max_len, cur_len)
                cur_len = 0
            else:
                cur_len += len(line.rstrip())
    return max(max_len, cur_len)


def blast_db_arg(db: Path) -> str:
    # BLAST parses database names as a space-separated list inside -db.
    value = str(db)
    return f'"{value}"' if any(char.isspace() for char in value) else value


def run_blast(fasta: Path, db: Path, out_tsv: Path, workers: int, evalue: float) -> None:
    cmd = [
        'blastn',
        '-query',       str(fasta),
        '-db',          blast_db_arg(db),
        '-out',         str(out_tsv),
        '-outfmt',      f'6 {" ".join(BLAST_FIELDS)}',
        '-evalue',      str(evalue),
        '-num_threads', str(workers),
        '-max_target_seqs', '5',
    ]

    start = time.time()
    proc  = subprocess.Popen(cmd, stderr=subprocess.PIPE)

    with Progress(
        SpinnerColumn(spinner_name='dots'),
        TextColumn("[bold green]Running BLAST"),
        TextColumn("[dim]({task.fields[threads]} threads)"),
        TimeElapsedColumn(),
        console=console,
    ) as progress:
        task = progress.add_task("blast", total=None, threads=workers)
        while proc.poll() is None:
            progress.advance(task)
            time.sleep(0.1)

    _, stderr = proc.communicate()
    if proc.returncode != 0:
        console.print(f"[red]BLAST failed:[/red]\n{stderr.decode()}")
        sys.exit(1)

    elapsed = time.time() - start
    console.print(f"  [dim]BLAST completed in {elapsed:.1f}s[/dim]")


def parse_blast(blast_tsv: Path, aro_index: dict,
                min_identity: float, min_qcovs: float,
                assembly_mode: bool = False, min_scovs: float = DEFAULT_SCOVS) -> list[dict]:
    results = []
    with open(blast_tsv, newline='') as f:
        for row in csv.DictReader(f, fieldnames=BLAST_FIELDS, delimiter='\t'):
            if float(row['pident']) < min_identity:
                continue
            align_len = int(row['length'])
            slen      = int(row['slen'])
            scovs     = 100.0 * align_len / slen if slen else 0.0
            if assembly_mode:
                if scovs < min_scovs:
                    continue
            else:
                if float(row['qcovs']) < min_qcovs:
                    continue
            aro_acc = parse_aro_from_sseqid(row['sseqid'])
            ann     = aro_index.get(aro_acc, {})
            results.append({
                'Query':                row['qseqid'],
                'Gene':                 ann.get('ARO Name') or ann.get('Model Name') or row['sseqid'],
                'AMR Gene Family':      ann.get('AMR Gene Family', '—'),
                'Drug Class':           ann.get('Drug Class', '—'),
                'Resistance Mechanism': ann.get('Resistance Mechanism', '—'),
                'ARO Accession':        aro_acc or '—',
                'Identity %':           float(row['pident']),
                'Query Coverage %':     float(row['qcovs']),
                'Gene Coverage %':      scovs,
                'Align Length':         align_len,
                'E-value':              float(row['evalue']),
                'Bitscore':             float(row['bitscore']),
            })
    results.sort(key=lambda r: (r['Query'], -r['Bitscore']))
    return results


def print_results_table(results: list[dict], assembly_mode: bool = False) -> None:
    if not results:
        console.print(Panel("[yellow]No AMR hits found above thresholds.[/yellow]",
                            title="Results", border_style="yellow"))
        return

    table = Table(
        box=box.ROUNDED,
        border_style="dim",
        header_style="bold white",
        show_lines=False,
        title=f"[bold]{len(results)} AMR Hit(s)[/bold]",
        title_style="bold green",
    )

    cov_header = "Gene Cov%" if assembly_mode else "Cov%"

    table.add_column("Query",     style="dim",   max_width=24, no_wrap=True)
    table.add_column("Gene",      style="bold",  max_width=20)
    table.add_column("Drug Class",               max_width=28)
    table.add_column("Family",                   max_width=20)
    table.add_column("Mechanism",                max_width=24)
    table.add_column("ID%",       justify="right")
    table.add_column(cov_header,  justify="right")
    table.add_column("E-value",   justify="right", style="dim")

    for r in results:
        dc     = r['Drug Class']
        color  = drug_color(dc)
        idpct  = r['Identity %']
        icolor = identity_color(idpct)

        dc_display = dc.split(';')[0].strip() if ';' in dc else dc
        cov_val = r['Gene Coverage %'] if assembly_mode else r['Query Coverage %']

        table.add_row(
            r['Query'],
            r['Gene'],
            Text(dc_display, style=color),
            r['AMR Gene Family'],
            r['Resistance Mechanism'],
            Text(f"{idpct:.1f}", style=icolor),
            f"{cov_val:.1f}",
            f"{r['E-value']:.1e}",
        )

    console.print()
    console.print(table)


def print_summary(results: list[dict], total_reads: int, out_path: Path,
                  xlsx_path: Path | None = None) -> None:
    reads_with_hits = len({r['Query'] for r in results})
    unique_genes    = len({r['Gene'] for r in results})

    drug_classes: dict[str, int] = {}
    for r in results:
        for dc in r['Drug Class'].split(';'):
            dc = dc.strip()
            if dc and dc != '—':
                drug_classes[dc] = drug_classes.get(dc, 0) + 1

    lines = [
        f"[dim]Reads searched :[/dim]  [bold]{total_reads:,}[/bold]",
        f"[dim]Reads with hits:[/dim]  [bold]{reads_with_hits:,}[/bold]  "
        f"[dim]({100*reads_with_hits/max(total_reads,1):.2f}%)[/dim]",
        f"[dim]Unique genes   :[/dim]  [bold]{unique_genes}[/bold]",
    ]

    if drug_classes:
        sorted_dc = sorted(drug_classes.items(), key=lambda x: -x[1])
        dc_str = ',  '.join(
            f"[{drug_color(dc)}]{dc}[/{drug_color(dc)}] [dim]×{n}[/dim]"
            for dc, n in sorted_dc
        )
        lines.append(f"[dim]Drug classes   :[/dim]  {dc_str}")

    lines.append(f"\n[dim]Saved to:[/dim]  [bold cyan]{out_path}[/bold cyan]")
    if xlsx_path:
        lines.append(f"[dim]Excel   :[/dim]  [bold cyan]{xlsx_path}[/bold cyan]")

    console.print(Panel('\n'.join(lines), title="[bold]Summary[/bold]",
                        border_style="green", padding=(1, 2)))


def write_tsv(results: list[dict], path: Path) -> None:
    if not results:
        return
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=list(results[0].keys()), delimiter='\t')
        writer.writeheader()
        writer.writerows(results)


# ---------------------------------------------------------------------------
# Excel output
# ---------------------------------------------------------------------------

def _clinical_tier(drug_class: str) -> int:
    dc = drug_class.lower()
    for keyword, tier in CLINICAL_PRIORITY:
        if keyword in dc:
            return tier
    return 10


def _sorted_by_danger(results: list[dict]) -> list[dict]:
    return sorted(results, key=lambda r: (_clinical_tier(r['Drug Class']), -r['Identity %']))


def write_xlsx(results: list[dict], path: Path, total_reads: int) -> None:
    try:
        from openpyxl import Workbook
        from openpyxl.styles import (
            Font, PatternFill, Alignment, Border, Side, GradientFill
        )
        from openpyxl.utils import get_column_letter
        from openpyxl.formatting.rule import ColorScaleRule, DataBarRule
        from openpyxl.chart import BarChart, PieChart, Reference
        from openpyxl.chart.series import DataPoint
    except ImportError:
        console.print("[yellow]openpyxl not installed — skipping Excel output. "
                      "Run: pip install openpyxl[/yellow]")
        return

    if not results:
        return

    wb = Workbook()
    wb.remove(wb.active)  # remove default sheet

    # ------------------------------------------------------------------
    # Shared style helpers
    # ------------------------------------------------------------------
    def hfill(hex_color: str) -> PatternFill:
        return PatternFill('solid', fgColor=hex_color)

    def hfont(bold=False, color='000000', size=11) -> Font:
        return Font(bold=bold, color=color, name='Calibri', size=size)

    thin = Side(style='thin', color='D0D0D0')
    border = Border(left=thin, right=thin, top=thin, bottom=thin)
    center = Alignment(horizontal='center', vertical='center', wrap_text=True)
    left   = Alignment(horizontal='left',   vertical='center', wrap_text=True)

    HEADER_FILL = hfill('1F3864')
    HEADER_FONT = hfont(bold=True, color='FFFFFF', size=11)
    ALT_FILL    = hfill('F2F2F2')

    # ------------------------------------------------------------------
    # Sheet 1: AMR Hits
    # ------------------------------------------------------------------
    ws = wb.create_sheet('AMR Hits')

    columns = [
        ('Rank',                 10),
        ('Gene',                 24),
        ('Drug Class',           28),
        ('AMR Gene Family',      22),
        ('Resistance Mechanism', 26),
        ('ARO Accession',        14),
        ('Identity %',           10),
        ('Coverage %',           10),
        ('Align Length',         11),
        ('E-value',              12),
        ('Bitscore',             14),
        ('Query Read',           28),
    ]

    # Header row
    for col_i, (col_name, col_w) in enumerate(columns, 1):
        cell = ws.cell(row=1, column=col_i, value=col_name)
        cell.fill   = HEADER_FILL
        cell.font   = HEADER_FONT
        cell.border = border
        cell.alignment = center
        ws.column_dimensions[get_column_letter(col_i)].width = col_w

    ws.row_dimensions[1].height = 28
    ws.freeze_panes = 'A2'
    ws.auto_filter.ref = f'A1:{get_column_letter(len(columns))}1'

    sorted_results = _sorted_by_danger(results)
    for row_i, r in enumerate(sorted_results, 2):
        tier   = _clinical_tier(r['Drug Class'])
        bg_hex = TIER_BG.get(tier, 'FFFFFF')
        fill   = hfill(bg_hex) if (row_i % 2 == 0) else (
            hfill(bg_hex) if tier <= 3 else ALT_FILL
        )
        # Always colour tiers 1-4 regardless of row parity; alternate grey for lower tiers
        fill = hfill(bg_hex) if tier <= 5 else (hfill('FFFFFF') if row_i % 2 else ALT_FILL)
        fcolor = '000000' if tier in TIER_FONT_DARK else '000000'
        font   = hfont(color=fcolor)
        bold_font = hfont(bold=True, color=fcolor)

        dc_display = r['Drug Class'].split(';')[0].strip() if ';' in r['Drug Class'] else r['Drug Class']

        row_vals = [
            row_i - 1,
            r['Gene'],
            dc_display,
            r['AMR Gene Family'],
            r['Resistance Mechanism'],
            r['ARO Accession'],
            round(r['Identity %'],    1),
            round(r['Query Coverage %'], 1),
            r['Align Length'],
            r['E-value'],
            round(r['Bitscore'], 1),
            r['Query'],
        ]
        for col_i, val in enumerate(row_vals, 1):
            cell = ws.cell(row=row_i, column=col_i, value=val)
            cell.fill      = fill
            cell.border    = border
            cell.alignment = center if col_i in (1, 6, 7, 8, 9, 10, 11) else left
            cell.font      = bold_font if col_i == 2 else font

        ws.row_dimensions[row_i].height = 18

    # Colour-scale conditional formatting on Identity % column (col 7)
    id_col = f'G2:G{len(sorted_results)+1}'
    ws.conditional_formatting.add(
        id_col,
        ColorScaleRule(
            start_type='num', start_value=80,  start_color='FF4444',
            mid_type='num',   mid_value=95,    mid_color='FFD966',
            end_type='num',   end_value=100,   end_color='00B050',
        )
    )

    # ------------------------------------------------------------------
    # Sheet 2: Drug Class Summary
    # ------------------------------------------------------------------
    ws2 = wb.create_sheet('Drug Class Summary')

    drug_counts: Counter = Counter()
    for r in results:
        for dc in r['Drug Class'].split(';'):
            dc = dc.strip()
            if dc and dc != '—':
                drug_counts[dc] += 1

    # Sort by tier then count descending
    sorted_dc = sorted(drug_counts.items(),
                       key=lambda x: (_clinical_tier(x[0]), -x[1]))

    summary_headers = [
        ('Drug Class', 32), ('Hit Count', 12), ('Clinical Priority', 18),
        ('Tier', 8), ('% of Hits', 12),
    ]
    for col_i, (h, w) in enumerate(summary_headers, 1):
        cell = ws2.cell(row=1, column=col_i, value=h)
        cell.fill = HEADER_FILL
        cell.font = HEADER_FONT
        cell.border = border
        cell.alignment = center
        ws2.column_dimensions[get_column_letter(col_i)].width = w
    ws2.row_dimensions[1].height = 28
    ws2.freeze_panes = 'A2'

    tier_labels = {
        1: 'CRITICAL – Last Resort',
        2: 'HIGH – Severely Limited Options',
        3: 'HIGH – Broad Resistance',
        4: 'MODERATE – Beta-Lactam Class',
        5: 'MODERATE – Aminoglycoside',
        6: 'LOW-MODERATE',
        7: 'LOW',
        8: 'LOW',
        9: 'LOW',
        10: 'OTHER',
    }

    total_hits = len(results)
    for row_i, (dc, count) in enumerate(sorted_dc, 2):
        tier   = _clinical_tier(dc)
        bg_hex = TIER_BG.get(tier, 'FFFFFF')
        fill   = hfill(bg_hex)
        font   = hfont(color='000000')
        vals   = [dc, count, tier_labels.get(tier, 'OTHER'), tier,
                  round(100 * count / max(total_hits, 1), 1)]
        for col_i, val in enumerate(vals, 1):
            cell = ws2.cell(row=row_i, column=col_i, value=val)
            cell.fill      = fill
            cell.border    = border
            cell.alignment = center if col_i > 1 else left
            cell.font      = hfont(bold=(tier <= 2), color='000000')
        ws2.row_dimensions[row_i].height = 18

    # Totals row
    total_row = len(sorted_dc) + 2
    ws2.cell(row=total_row, column=1, value='TOTAL').font = hfont(bold=True)
    ws2.cell(row=total_row, column=2, value=total_hits).font = hfont(bold=True)
    ws2.cell(row=total_row, column=5, value=100.0).font = hfont(bold=True)

    # ------------------------------------------------------------------
    # Sheet 3: Summary Stats
    # ------------------------------------------------------------------
    ws3 = wb.create_sheet('Summary Stats')

    reads_with_hits = len({r['Query'] for r in results})
    unique_genes    = len({r['Gene'] for r in results})
    mechs: Counter  = Counter()
    for r in results:
        mechs[r['Resistance Mechanism']] += 1

    def stat_row(ws, row, label, value, fill=None):
        lc = ws.cell(row=row, column=1, value=label)
        vc = ws.cell(row=row, column=2, value=value)
        lc.font = hfont(bold=True)
        vc.font = hfont()
        lc.alignment = left
        vc.alignment = center
        if fill:
            lc.fill = fill
            vc.fill = fill
        lc.border = border
        vc.border = border

    ws3.column_dimensions['A'].width = 28
    ws3.column_dimensions['B'].width = 18

    title_cell = ws3.cell(row=1, column=1, value='AMR Search — Run Summary')
    title_cell.font = Font(bold=True, size=14, name='Calibri', color='1F3864')
    ws3.merge_cells('A1:B1')
    ws3.row_dimensions[1].height = 24

    stat_row(ws3, 2,  'Total Reads Searched',   total_reads,       hfill('EBF5FB'))
    stat_row(ws3, 3,  'Reads with AMR Hits',    reads_with_hits,   hfill('EBF5FB'))
    stat_row(ws3, 4,  'Hit Rate (%)',            round(100*reads_with_hits/max(total_reads,1),2), hfill('EBF5FB'))
    stat_row(ws3, 5,  'Total AMR Hits',          total_hits,        hfill('FDEDEC'))
    stat_row(ws3, 6,  'Unique Genes Detected',   unique_genes,      hfill('FDEDEC'))
    stat_row(ws3, 7,  'Drug Classes Detected',   len(drug_counts),  hfill('FEF9E7'))

    ws3.cell(row=9, column=1, value='Top 5 Resistance Mechanisms').font = hfont(bold=True, size=11)
    for i, (mech, cnt) in enumerate(mechs.most_common(5), 10):
        ws3.cell(row=i, column=1, value=mech).font  = hfont()
        ws3.cell(row=i, column=2, value=cnt).font   = hfont()
        ws3.cell(row=i, column=1).border = border
        ws3.cell(row=i, column=2).border = border
        ws3.cell(row=i, column=1).fill = hfill('EAF2FF')
        ws3.cell(row=i, column=2).fill = hfill('EAF2FF')

    # ------------------------------------------------------------------
    # Sheet 4: Charts
    # ------------------------------------------------------------------
    ws4 = wb.create_sheet('Charts')

    # Write drug-class data for chart (reference Sheet 2)
    # Bar chart: top 15 drug classes by hit count
    chart_dc = sorted_dc[:15]
    ws4.cell(row=1, column=1, value='Drug Class').font = HEADER_FONT
    ws4.cell(row=1, column=1).fill = HEADER_FILL
    ws4.cell(row=1, column=2, value='Hits').font = HEADER_FONT
    ws4.cell(row=1, column=2).fill = HEADER_FILL
    ws4.column_dimensions['A'].width = 32
    ws4.column_dimensions['B'].width = 10

    for i, (dc, cnt) in enumerate(chart_dc, 2):
        ws4.cell(row=i, column=1, value=dc)
        ws4.cell(row=i, column=2, value=cnt)

    # Bar chart
    bar = BarChart()
    bar.type    = 'bar'
    bar.title   = 'AMR Hits by Drug Class (Top 15)'
    bar.y_axis.title = 'Drug Class'
    bar.x_axis.title = 'Number of Hits'
    bar.style   = 10
    bar.width   = 22
    bar.height  = 14

    data_ref = Reference(ws4, min_col=2, min_row=1, max_row=len(chart_dc)+1)
    cats_ref = Reference(ws4, min_col=1, min_row=2, max_row=len(chart_dc)+1)
    bar.add_data(data_ref, titles_from_data=True)
    bar.set_categories(cats_ref)
    bar.series[0].graphicalProperties.solidFill = '1F3864'
    ws4.add_chart(bar, 'D1')

    # Pie chart: resistance mechanisms
    mech_data = mechs.most_common(8)
    mech_start = len(chart_dc) + 4
    ws4.cell(row=mech_start, column=1, value='Resistance Mechanism').font = HEADER_FONT
    ws4.cell(row=mech_start, column=1).fill = HEADER_FILL
    ws4.cell(row=mech_start, column=2, value='Hits').font = HEADER_FONT
    ws4.cell(row=mech_start, column=2).fill = HEADER_FILL

    for i, (mech, cnt) in enumerate(mech_data, mech_start + 1):
        ws4.cell(row=i, column=1, value=mech)
        ws4.cell(row=i, column=2, value=cnt)

    pie = PieChart()
    pie.title  = 'Resistance Mechanisms'
    pie.style  = 10
    pie.width  = 16
    pie.height = 12

    pie_data = Reference(ws4, min_col=2, min_row=mech_start, max_row=mech_start+len(mech_data))
    pie_cats = Reference(ws4, min_col=1, min_row=mech_start+1, max_row=mech_start+len(mech_data))
    pie.add_data(pie_data, titles_from_data=True)
    pie.set_categories(pie_cats)
    ws4.add_chart(pie, 'S1')

    # ------------------------------------------------------------------
    # Tab colours
    # ------------------------------------------------------------------
    ws.sheet_properties.tabColor  = 'FF4444'
    ws2.sheet_properties.tabColor = '1F3864'
    ws3.sheet_properties.tabColor = '00B050'
    ws4.sheet_properties.tabColor = 'FFB300'

    # ------------------------------------------------------------------
    # Autofit all columns across every sheet
    # ------------------------------------------------------------------
    def autofit(sheet, min_w=8, max_w=60):
        for col in sheet.columns:
            best = max(
                (len(str(cell.value)) for cell in col if cell.value is not None),
                default=0,
            )
            letter = get_column_letter(col[0].column)
            current = sheet.column_dimensions.get(letter)
            width = min(max(best * 1.15 + 3, current.width if current else min_w), max_w)
            sheet.column_dimensions[letter].width = width
            for cell in col:
                if cell.alignment.wrap_text and isinstance(cell.value, str):
                    lines = textwrap.wrap(cell.value, width=max(1, int(width * .85) - 2))
                    row = sheet.row_dimensions[cell.row]
                    row.height = max(row.height or 18, 16 * len(lines) + 5)

    for sheet in (ws, ws2, ws3, ws4):
        autofit(sheet)

    wb.save(str(path))
    console.print(f"  [dim]Excel report:[/dim]  [bold cyan]{path}[/bold cyan]")


def main():
    ap = argparse.ArgumentParser(description='Search reads for AMR genes against CARD')
    ap.add_argument('--input',  required=True,
                    help='Input reads: .fasta, .fa, .fastq, .fq, .fastqsanger, or .ab1')
    ap.add_argument('--db',     default='amr_db',
                    help='BLAST DB prefix (default: amr_db)')
    ap.add_argument('--index',  default=None,
                    help='ARO index TSV (default: <db>_aro_index.tsv)')
    ap.add_argument('--out',    default=None,
                    help='Output TSV (default: reports/<input_stem>_amr_hits.tsv)')
    ap.add_argument('--xlsx',   default=None,
                    help='Excel report path (default: reports/<input_stem>_amr_hits.xlsx)')
    ap.add_argument('--min-identity', type=float, default=DEFAULT_IDENTITY, dest='min_identity',
                    help=f'Minimum %% identity (default: {DEFAULT_IDENTITY})')
    ap.add_argument('--min-coverage', type=float, default=DEFAULT_QCOVS, dest='min_qcovs',
                    help=f'Minimum query coverage %% for read mode (default: {DEFAULT_QCOVS})')
    ap.add_argument('--min-gene-coverage', type=float, default=DEFAULT_SCOVS, dest='min_scovs',
                    help=f'Minimum gene coverage %% for assembly mode (default: {DEFAULT_SCOVS})')
    ap.add_argument('--assembly', action='store_true', default=None,
                    help='Force assembly mode (gene coverage filter instead of query coverage)')
    ap.add_argument('--evalue', type=float, default=DEFAULT_EVALUE,
                    help=f'BLAST e-value cutoff (default: {DEFAULT_EVALUE:.0e})')
    ap.add_argument('--workers', type=int, default=DEFAULT_WORKERS,
                    help=f'BLAST threads (default: {DEFAULT_WORKERS})')
    args = ap.parse_args()

    input_path = Path(args.input)
    if not input_path.exists():
        console.print(f"[red]Input file not found:[/red] {input_path}")
        sys.exit(1)

    reports_dir = Path('reports')
    reports_dir.mkdir(exist_ok=True)

    db_path    = Path(args.db)
    index_path = Path(args.index) if args.index else db_path.with_name(db_path.stem + '_aro_index.tsv')
    out_path   = Path(args.out)   if args.out   else \
                 reports_dir / (input_path.stem + '_amr_hits.tsv')
    xlsx_path  = Path(args.xlsx)  if args.xlsx  else \
                 reports_dir / (input_path.stem + '_amr_hits.xlsx')

    console.print(Panel(
        f"[dim]Input  :[/dim]  [bold]{input_path}[/bold]\n"
        f"[dim]DB     :[/dim]  [bold]{db_path}[/bold]\n"
        f"[dim]Output :[/dim]  [bold]{out_path}[/bold]\n"
        f"[dim]Filters:[/dim]  "
        f"identity [bold]≥ {args.min_identity}%[/bold]  "
        f"coverage [bold]≥ {args.min_qcovs}%[/bold]  "
        f"e-value [bold]≤ {args.evalue:.0e}[/bold]  "
        f"threads [bold]{args.workers}[/bold]",
        title="[bold]AMR Search[/bold]",
        border_style="cyan",
        padding=(1, 2),
    ))

    with console.status("[cyan]Loading ARO index…"):
        aro_index = load_aro_index(index_path)
    if aro_index:
        console.print(f"  [dim]ARO index:[/dim] {len(aro_index)//2:,} entries loaded")
    else:
        console.print("[yellow]WARNING: ARO index not found — hits will not be annotated[/yellow]")

    console.print()

    with tempfile.TemporaryDirectory(prefix='amr_search_') as tmp_str:
        tmp       = Path(tmp_str)
        fasta, n  = prepare_fasta(input_path, tmp)
        blast_out = tmp / 'blast_raw.tsv'

        # Auto-detect assembly vs. read mode if not forced by the user.
        if args.assembly is None:
            longest = max_seq_len(fasta)
            assembly_mode = longest >= ASSEMBLY_SEQ_LEN_THRESHOLD
        else:
            assembly_mode = args.assembly

        mode_label = "[yellow]assembly[/yellow]" if assembly_mode else "[cyan]reads[/cyan]"
        console.print(f"\n  [dim]Sequences to search:[/dim] [bold]{n:,}[/bold]  "
                      f"[dim]mode:[/dim] {mode_label}")
        if assembly_mode:
            console.print(f"  [dim](using gene coverage ≥ {args.min_scovs}% filter)[/dim]")
        console.print()

        run_blast(fasta, db_path, blast_out, args.workers, args.evalue)
        results = parse_blast(blast_out, aro_index, args.min_identity, args.min_qcovs,
                              assembly_mode=assembly_mode, min_scovs=args.min_scovs)

    print_results_table(results, assembly_mode=assembly_mode)
    write_tsv(results, out_path)
    with console.status("[cyan]Writing Excel report…"):
        write_xlsx(results, xlsx_path, n)
    print_summary(results, n, out_path, xlsx_path)


if __name__ == '__main__':
    main()
