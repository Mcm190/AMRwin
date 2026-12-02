"""Desktop interface for the CARD BLAST pipeline."""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, scrolledtext
import threading
import queue
import os
import shutil
import subprocess
import sys
import csv
import tempfile
import time
import re
from pathlib import Path
from collections import Counter
from itertools import groupby

# ── locate app base directory (works both frozen and from source) ────────────
if getattr(sys, 'frozen', False):
    _BASE = Path(sys.executable).parent
    _SRC  = Path(sys._MEIPASS)
else:
    _BASE = Path(__file__).parent
    _SRC  = _BASE

if sys.platform == 'win32':
    _DATA = Path(os.environ.get('LOCALAPPDATA') or Path.home()) / 'AMRWin'
    _BLAST_SUFFIX = '.exe'
else:
    _DATA = Path(os.environ.get('XDG_DATA_HOME') or Path.home() / '.local' / 'share') / 'amrwin'
    _BLAST_SUFFIX = ''
_REPORTS = (_DATA if os.environ.get('APPIMAGE') else _BASE) / 'reports'

# ── import pure-logic functions from amr_search.py ──────────────────────────
sys.path.insert(0, str(_SRC))
from amr_search import (
    load_aro_index, parse_blast, write_tsv, write_xlsx,
    blast_db_arg, BLAST_FIELDS,
    DEFAULT_IDENTITY, DEFAULT_QCOVS, DEFAULT_SCOVS, DEFAULT_EVALUE,
    DEFAULT_WORKERS, ASSEMBLY_SEQ_LEN_THRESHOLD,
)
from loaders.build_amr_db import CARD_VERSION, build_card_db, card_version_status, latest_card_version
from sequence_input import SEQUENCE_FILTERS, input_name, prepare_sequence, remote_input, report_stem

_CARD_DB = _DATA / 'card' / CARD_VERSION / 'amr_db'

# ── constants ────────────────────────────────────────────────────────────────
DRUG_COLOR_MAP: dict[str, str] = {
    'carbapenem':      '#FF6B6B',
    'colistin':        '#FF6B6B',
    'polymyxin':       '#FF6B6B',
    'beta-lactam':     '#FFA07A',
    'glycopeptide':    '#DA70D6',
    'vancomycin':      '#DA70D6',
    'fluoroquinolone': '#FFD700',
    'quinolone':       '#FFD700',
    'aminoglycoside':  '#ADFF2F',
    'tetracycline':    '#90EE90',
    'macrolide':       '#40E0D0',
    'rifamycin':       '#87CEEB',
    'sulfonamide':     '#9370DB',
    'trimethoprim':    '#9370DB',
    'chloramphenicol': '#FF69B4',
    'lincosamide':     '#87CEFA',
    'streptogramin':   '#DDA0DD',
}

AMR_COL_DEFS = [
    ('Gene',       'Gene',                 160, False),
    ('Drug Class', 'Drug Class',           180, False),
    ('Family',     'AMR Gene Family',      140, False),
    ('Mechanism',  'Resistance Mechanism', 160, False),
    ('Identity%',  'Identity %',            75, True),
    ('Coverage%',  'Query Coverage %',      80, True),
    ('E-value',    'E-value',               80, True),
    ('Bitscore',   'Bitscore',              70, True),
    ('Query',      'Query',                200, False),
]

SPECIES_COL_DEFS = [
    ('Rank',        55, True),
    ('Candidate Species', 120, False),
    ('Input Seqs',  80, True),
    ('Best Bit Score', 95, True),
    ('Avg ID%',     75, True),
    ('Min ID%',     70, True),
    ('Max ID%',     70, True),
    ('Avg 16S Cov%', 75, True),
    ('Top Hit ID',  200, False),
]

SPECIES_FIELDS = 'qseqid pident qstart qend qlen sstart send slen evalue bitscore stitle'
SPECIES_MIN_COVERAGE = 80.0
SPECIES_SCORE_FRACTION = 0.94
SPECIES_IDENTITY_MARGIN = 0.8


# ── helpers ──────────────────────────────────────────────────────────────────

def tag_for(drug_class: str) -> str:
    dc = drug_class.lower()
    for kw in DRUG_COLOR_MAP:
        if kw in dc:
            return kw
    return ''


def parse_species_name(stitle: str) -> str:
    """Extract 'Genus species' from an NCBI 16S sequence title."""
    title = re.sub(r'^[A-Z]{1,2}_?\d+\.\d+\s+', '', stitle.strip())
    words = title.split()
    if not words:
        return stitle[:50]
    skip = {'uncultured', 'unclassified', 'environmental', 'candidate', 'synthetic', 'bacterium'}
    if words[0].lower() in skip and len(words) > 2:
        return ' '.join(words[1:3])
    return ' '.join(words[:2]) if len(words) >= 2 else words[0]


def parse_species_hits(blast_output: Path) -> list[dict]:
    """Keep one comparable alignment per candidate species and input sequence."""
    hits = []
    with blast_output.open(encoding='utf-8', errors='replace') as file:
        rows = csv.reader(file, delimiter='\t', quoting=csv.QUOTE_NONE)
        for query, alignments in groupby(rows, key=lambda row: row[0]):
            by_species = {}
            for _, identity, qstart, qend, qlen, sstart, send, slen, evalue, bitscore, *title in alignments:
                qcov = 100 * (abs(int(qend) - int(qstart)) + 1) / int(qlen)
                ref_cov = 100 * (abs(int(send) - int(sstart)) + 1) / int(slen)
                if max(qcov, ref_cov) < SPECIES_MIN_COVERAGE:
                    continue
                stitle = '\t'.join(title)
                species = parse_species_name(stitle)
                hit = {'qseqid': query, 'species': species, 'pident': float(identity),
                       'qcovs': qcov, 'ref_cov': ref_cov, 'evalue': float(evalue),
                       'bitscore': float(bitscore), 'stitle': stitle}
                previous = by_species.get(species)
                if previous is None or (hit['bitscore'], hit['pident']) > (previous['bitscore'], previous['pident']):
                    by_species[species] = hit
            if not by_species:
                continue
            best = max(by_species.values(), key=lambda h: (h['bitscore'], h['pident']))
            # Compare similarly strong alignments. Partial references can score lower
            # despite nearly identical bases across their comparable span.
            hits.extend(hit for hit in by_species.values()
                        if hit['bitscore'] >= best['bitscore'] * SPECIES_SCORE_FRACTION
                        and hit['pident'] >= best['pident'] - SPECIES_IDENTITY_MARGIN)
    return hits


def rank_species_candidates(hits: list[dict]) -> list[tuple[str, list[dict]]]:
    by_species: dict[str, list[dict]] = {}
    for hit in hits:
        by_species.setdefault(hit['species'], []).append(hit)
    for matches in by_species.values():
        matches.sort(key=lambda hit: (hit['bitscore'], hit['pident']), reverse=True)
    return sorted(by_species.items(), key=lambda row: (-len(row[1]), -row[1][0]['bitscore'], row[0]))


def _blast_tool(name: str) -> str:
    for base in (_SRC, _BASE):
        tool = base / 'bin' / f'{name}{_BLAST_SUFFIX}'
        if tool.is_file():
            return str(tool.resolve())
    return shutil.which(name) or name


def _tool_env(executable: str) -> dict[str, str] | None:
    if (sys.platform != 'linux' or not getattr(sys, 'frozen', False)
            or Path(executable).resolve().parent == _SRC / 'bin'):
        return None
    env = os.environ.copy()
    env.pop('LD_LIBRARY_PATH', None)
    if 'LD_LIBRARY_PATH_ORIG' in env:
        env['LD_LIBRARY_PATH'] = env['LD_LIBRARY_PATH_ORIG']
    return env


# ── AMR search worker ─────────────────────────────────────────────────────────

class SearchWorker(threading.Thread):
    def __init__(self, params: dict, msg_queue: queue.Queue):
        super().__init__(daemon=True)
        self.params = params
        self.q = msg_queue

    def emit(self, kind: str, **data):
        self.q.put({'kind': kind, **data})

    def run(self):
        try:
            self._run()
        except Exception as exc:
            import traceback
            self.emit('error', msg=f"{exc}\n\n{traceback.format_exc()}")

    def _run(self):
        p = self.params
        source = p['input']
        db_path    = Path(p['db'])
        index_path = Path(p['index']) if p.get('index') else \
                     db_path.with_name(db_path.stem + '_aro_index.tsv')
        out_path   = Path(p['out'])
        xlsx_path  = Path(p['xlsx'])

        label = (input_name(source) or 'sequence link') if remote_input(source) else source
        self.emit('log', msg=f"Input:  {label}")
        self.emit('log', msg=f"AMR DB: {db_path}")
        self.emit('log', msg=f"Params: identity>={p['min_identity']}%  "
                             f"coverage>={p['min_qcovs']}%  "
                             f"e-value<={p['evalue']:.0e}  threads={p['workers']}")

        self.emit('status', msg="Loading ARO index...")
        aro_index = load_aro_index(index_path)
        n_entries = len(aro_index) // 2
        if aro_index:
            self.emit('log', msg=f"ARO index: {n_entries:,} entries")
        else:
            self.emit('log', msg="WARNING: ARO index not found — hits will not be annotated")

        with tempfile.TemporaryDirectory(prefix='amr_gui_') as tmp_str:
            tmp = Path(tmp_str)
            prepared = prepare_sequence(source, tmp, lambda msg: self.emit('status', msg=msg))
            fasta, n = prepared.fasta, prepared.count

            self.emit('log', msg=f"Sequences: {n:,}")
            self.emit('progress', value=5, msg=f"{n:,} sequences ready")

            force = p.get('force_assembly')
            if force is None:
                longest = prepared.longest
                assembly_mode = longest >= ASSEMBLY_SEQ_LEN_THRESHOLD
                self.emit('log', msg=f"Mode auto: {'assembly' if assembly_mode else 'reads'} "
                                     f"(longest seq {longest:,} bp)")
            else:
                assembly_mode = force
                self.emit('log', msg=f"Mode: {'assembly' if assembly_mode else 'reads'} (forced)")

            self.emit('status', msg="Running AMR BLAST...")
            self.emit('progress', value=10, msg="Starting BLAST...")
            blast_out = tmp / 'blast_raw.tsv'
            blastn = p.get('blastn_path') or 'blastn'

            cmd = [
                blastn, '-query', str(fasta), '-db', blast_db_arg(db_path),
                '-out', str(blast_out),
                '-outfmt', f'6 {" ".join(BLAST_FIELDS)}',
                '-evalue', str(p['evalue']),
                '-num_threads', str(p['workers']),
                '-max_target_seqs', '5',
            ]
            self.emit('log', msg="CMD: " + " ".join(cmd))
            start = time.time()
            proc = subprocess.Popen(
                cmd, stderr=subprocess.PIPE, stdout=subprocess.DEVNULL,
                creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0,
                env=_tool_env(blastn),
            )
            self.emit('progress', value=-1, msg="AMR BLAST running...")
            while True:
                try:
                    _, stderr = proc.communicate(timeout=0.4)
                    break
                except subprocess.TimeoutExpired:
                    self.emit('progress', value=-1, msg=f"AMR BLAST running... {time.time()-start:.0f}s")
            elapsed = time.time() - start
            if proc.returncode != 0:
                self.emit('error', msg=f"BLAST failed (exit {proc.returncode}):\n"
                                       f"{stderr.decode(errors='replace')}")
                return

            self.emit('log', msg=f"AMR BLAST done in {elapsed:.1f}s")
            self.emit('progress', value=80, msg="Parsing AMR results...")

            results = parse_blast(
                blast_out, aro_index, p['min_identity'], p['min_qcovs'],
                assembly_mode=assembly_mode, min_scovs=p['min_scovs'],
            )
            self.emit('log', msg=f"AMR hits: {len(results)}")

            self.emit('progress', value=90, msg="Writing outputs...")
            out_path.parent.mkdir(parents=True, exist_ok=True)
            write_tsv(results, out_path)
            write_xlsx(results, xlsx_path, n)
            self.emit('log', msg=f"Saved: {out_path.name}  |  {xlsx_path.name}")

            self.emit('progress', value=100, msg="AMR search done")
            sp_db = p['sp_db']
            speciation = bool(sp_db) and any(Path(sp_db + ext).is_file() for ext in ('.nin', '.ndb'))
            self.emit('done', results=results, total=n,
                      assembly_mode=assembly_mode, speciation=speciation)
            if speciation:
                SpeciationWorker(p, self.q).run(fasta, tmp)


# ── Speciation worker ─────────────────────────────────────────────────────────

class SpeciationWorker:
    def __init__(self, params: dict, msg_queue: queue.Queue):
        self.params = params
        self.q = msg_queue

    def emit(self, kind: str, **data):
        self.q.put({'kind': 'sp_' + kind, **data})

    def run(self, fasta: Path, tmp: Path):
        p = self.params
        sp_db = Path(p['sp_db'])
        blastn = p.get('blastn_path') or 'blastn'
        self.emit('log', msg=f"Species DB: {sp_db}")

        sp_out = tmp / 'species_raw.tsv'
        cmd = [
            blastn,
            '-query',           str(fasta),
            '-db',              blast_db_arg(sp_db),
            '-out',             str(sp_out),
            '-outfmt',          f'6 {SPECIES_FIELDS}',
            '-evalue',          '1e-6',
            '-num_threads',     str(p.get('workers', 4)),
            '-max_target_seqs', '50',
            '-max_hsps',        '1',
            '-perc_identity',   '80',
        ]
        self.emit('log', msg="Species CMD: " + " ".join(cmd))
        self.emit('status', msg="Running species BLAST...")
        self.emit('progress', value=0, msg="Species BLAST starting...")

        start = time.time()
        proc = subprocess.Popen(
            cmd, stderr=subprocess.PIPE, stdout=subprocess.DEVNULL,
            creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == 'win32' else 0,
            env=_tool_env(blastn),
        )
        self.emit('progress', value=-1, msg="Species BLAST running...")
        while True:
            try:
                _, stderr = proc.communicate(timeout=0.4)
                break
            except subprocess.TimeoutExpired:
                self.emit('progress', value=-1, msg=f"Species BLAST... {time.time()-start:.0f}s")
        elapsed = time.time() - start

        if proc.returncode != 0:
            self.emit('error', msg=f"Species BLAST failed:\n{stderr.decode(errors='replace')}")
            return

        self.emit('log', msg=f"Species BLAST done in {elapsed:.1f}s")
        self.emit('progress', value=90, msg="Parsing species hits...")

        hits = parse_species_hits(sp_out)
        self.emit('log', msg=f"Candidate matches: {len(hits)}")
        self.emit('progress', value=100, msg="Speciation done")
        self.emit('done', hits=hits, elapsed=elapsed)


# ── CARD setup worker ──────────────────────────────────────────────────────────

class CardSetupWorker(threading.Thread):
    def __init__(self, msg_queue: queue.Queue):
        super().__init__(daemon=True)
        self.q = msg_queue

    def run(self):
        try:
            self._install()
        except Exception as exc:
            self.q.put({'kind': 'card_error', 'msg': str(exc)})
        else:
            self.q.put({'kind': 'card_done'})

    def _install(self):
        if _CARD_DB.with_suffix('.nin').is_file():
            return
        dest = _CARD_DB.parent
        dest.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='card_', dir=dest.parent) as tmp:
            stage = Path(tmp) / dest.name
            executable = _blast_tool('makeblastdb')
            build_card_db(stage / _CARD_DB.name, executable=executable,
                          env=_tool_env(executable), progress=self._report_progress)
            (stage / f'{_CARD_DB.name}_sequences.fna').unlink()
            try:
                stage.replace(dest)
            except OSError:
                if not _CARD_DB.with_suffix('.nin').is_file():
                    raise

    def _report_progress(self, value: int | None, message: str):
        self.q.put({'kind': 'card_progress', 'value': value, 'msg': message})


class CardSetupDialog(tk.Toplevel):
    def __init__(self, parent: tk.Tk, start_setup, *, initial: bool):
        super().__init__(parent)
        self.withdraw()
        self.transient(parent)
        self.title('Initial Setup' if initial else 'CARD Setup')
        self.resizable(False, False)

        content = ttk.Frame(self, padding=18)
        content.pack(fill=tk.BOTH, expand=True)
        ttk.Label(content, text=f'CARD {CARD_VERSION}', font=('Segoe UI', 11, 'bold')).pack(anchor=tk.W)
        self.status = tk.StringVar(value='Set up the CARD reference database to run AMR searches. '
                                        'AMRWin downloads the data from McMaster University.')
        ttk.Label(content, textvariable=self.status, wraplength=390).pack(anchor=tk.W, pady=(6, 12))
        self.progress = ttk.Progressbar(content, length=390, maximum=100)
        self.progress.pack(fill=tk.X)

        buttons = ttk.Frame(content)
        buttons.pack(fill=tk.X, pady=(14, 0))
        self.dismiss = ttk.Button(buttons, text='Later', command=self.destroy)
        self.dismiss.pack(side=tk.RIGHT)
        self.start = ttk.Button(buttons, text=f'Set up CARD {CARD_VERSION}', command=start_setup)
        self.start.pack(side=tk.RIGHT, padx=(0, 8))
        self.protocol('WM_DELETE_WINDOW', self.dismiss.invoke)
        self._map_binding = self.bind('<Map>', self._activate, add='+')
        self.after_idle(self._show)

    def _show(self):
        self.update_idletasks()
        parent = self.master
        x = parent.winfo_rootx() + (parent.winfo_width() - self.winfo_reqwidth()) // 2
        y = parent.winfo_rooty() + (parent.winfo_height() - self.winfo_reqheight()) // 2
        self.geometry(f'{x:+d}{y:+d}')
        self.deiconify()

    def _activate(self, event):
        if event.widget is self:
            self.unbind('<Map>', self._map_binding)
            self.lift(self.master)
            self.grab_set()
            if self.start.instate(['!disabled']):
                self.start.focus_set()

    def begin(self):
        self.start.state(['disabled'])
        self.dismiss.state(['disabled'])
        self.update_progress(None, 'Starting CARD setup…')

    def update_progress(self, value: int | None, message: str):
        self.status.set(message)
        self.progress.stop()
        if value is None:
            self.progress.configure(mode='indeterminate')
            self.progress.start(12)
        else:
            self.progress.configure(mode='determinate', value=value)

    def ready(self):
        self.update_progress(100, 'Ready. The AMR database and ARO index are set up.')
        self.start.pack_forget()
        self.dismiss.configure(text='OK', state=tk.NORMAL)
        self.dismiss.focus_set()
        self.bind('<Return>', lambda _event: self.dismiss.invoke())

    def failed(self, message: str):
        self.update_progress(0, f'CARD setup failed.\n\n{message}')
        self.start.configure(text='Retry', state=tk.NORMAL)
        self.dismiss.configure(text='Close', state=tk.NORMAL)


# ── main application ──────────────────────────────────────────────────────────

class AMRSearchApp:
    def __init__(self, root: tk.Tk, source: str = ''):
        self.root = root
        self.root.title("AMR Search — CARD BLAST + Speciation")
        self.root.geometry("1220x860")
        self.root.minsize(960, 640)

        self._results: list[dict] = []
        self._sp_hits: list[dict] = []
        self._last_n    = 0
        self._last_out  = ''
        self._last_xlsx = ''
        self._queue: queue.Queue = queue.Queue()
        self._amr_sort_col = ''
        self._amr_sort_rev = False
        self._sp_sort_col  = ''
        self._sp_sort_rev  = False
        self._latest_card: str | None = None
        self._card_dialog: CardSetupDialog | None = None

        self._setup_styles()
        self._build_ui()
        self._poll_queue()
        self._auto_fill_paths()
        self.input_var.set(source)
        self.db_var.trace_add('write', self._refresh_card_status)
        self._first_map_binding = self.root.bind('<Map>', self._after_first_map, add='+')

    def _setup_styles(self):
        style = ttk.Style()
        for theme in ('vista', 'winnative', 'clam', 'alt', 'default'):
            if theme in style.theme_names():
                style.theme_use(theme)
                break
        style.configure('Run.TButton',     font=('Segoe UI', 11, 'bold'), padding=(14, 7))
        style.configure('DL.TButton',      font=('Segoe UI', 9), padding=(6, 4))
        style.configure('Section.TLabelframe.Label', font=('Segoe UI', 9, 'bold'))
        style.configure('Treeview',        rowheight=23, font=('Segoe UI', 9))
        style.configure('Treeview.Heading', font=('Segoe UI', 9, 'bold'))
        style.configure('Status.TLabel',   relief='sunken', padding=(4, 2))
        style.configure('Call.TLabel',     font=('Segoe UI', 12, 'bold'))

    # ── UI ────────────────────────────────────────────────────────────────

    def _build_ui(self):
        menu = tk.Menu(self.root)
        help_menu = tk.Menu(menu, tearoff=False)
        help_menu.add_command(label='About AMRWin', command=self._show_about)
        menu.add_cascade(label='Help', menu=help_menu)
        self.root.configure(menu=menu)

        paned = ttk.PanedWindow(self.root, orient=tk.HORIZONTAL)
        paned.pack(fill=tk.BOTH, expand=True, padx=6, pady=6)

        left = ttk.Frame(paned, width=345)
        left.pack_propagate(False)
        paned.add(left, weight=0)

        footer = ttk.Frame(left)
        footer.pack(side=tk.BOTTOM, fill=tk.X)
        self._build_run(footer)
        self._build_settings(left)

        right = ttk.Frame(paned)
        paned.add(right, weight=1)
        self._build_results(right)

        self._status_var = tk.StringVar(value="Ready")
        ttk.Label(self.root, textvariable=self._status_var,
                  style='Status.TLabel').pack(side=tk.BOTTOM, fill=tk.X)

    def _build_settings(self, parent):
        canvas = tk.Canvas(parent, borderwidth=0, highlightthickness=0,
                           background=ttk.Style().lookup('TFrame', 'background'))
        bar = ttk.Scrollbar(parent, orient=tk.VERTICAL, command=canvas.yview)
        canvas.configure(yscrollcommand=bar.set)
        bar.pack(side=tk.RIGHT, fill=tk.Y)
        canvas.pack(fill=tk.BOTH, expand=True)

        settings = ttk.Frame(canvas)
        item = canvas.create_window(0, 0, window=settings, anchor=tk.NW)
        settings.bind('<Configure>', lambda _: canvas.configure(scrollregion=canvas.bbox(item)))
        canvas.bind('<Configure>', lambda event: canvas.itemconfigure(item, width=event.width))
        self._build_files(settings)
        self._build_params(settings)

        def scroll(event):
            if canvas.yview() != (0.0, 1.0):
                upward = event.num == 4 or event.delta > 0
                canvas.yview_scroll(-1 if upward else 1, 'units')
                return 'break'

        def bind_scroll(widget):
            widget.bindtags(('SettingsScroll', *widget.bindtags()))
            for child in widget.winfo_children():
                bind_scroll(child)

        for event in ('<MouseWheel>', '<Button-4>', '<Button-5>'):
            canvas.bind_class('SettingsScroll', event, scroll)
        bind_scroll(canvas)

    def _build_files(self, parent):
        frm = ttk.LabelFrame(parent, text="Files", padding=8, style='Section.TLabelframe')
        frm.pack(fill=tk.X, padx=6, pady=(6, 3))

        self.input_var   = tk.StringVar()
        self.db_var      = tk.StringVar()
        self.index_var   = tk.StringVar()
        self.sp_db_var   = tk.StringVar()
        self.outdir_var  = tk.StringVar()

        for label, var, cmd in [
            ("Sequence file or URL", self.input_var, self._browse_input),
            ("AMR DB",     self.db_var,     self._browse_db),
            ("ARO Index",  self.index_var,  self._browse_index),
            ("Output Dir", self.outdir_var, self._browse_outdir),
        ]:
            ttk.Label(frm, text=label + ":").pack(anchor=tk.W)
            row = ttk.Frame(frm)
            row.pack(fill=tk.X, pady=(0, 4))
            ttk.Entry(row, textvariable=var).pack(side=tk.LEFT, fill=tk.X, expand=True)
            ttk.Button(row, text="...", width=3, command=cmd).pack(side=tk.LEFT, padx=(3, 0))

        card_row = ttk.Frame(frm)
        card_row.pack(fill=tk.X)
        self.card_btn = ttk.Button(card_row, text=f"Set up CARD {CARD_VERSION}", command=self._setup_card)
        self.card_btn.pack(side=tk.LEFT, padx=(0, 4))
        self.card_check_btn = ttk.Button(card_row, text="Check CARD version", command=self._check_card_version)
        self.card_check_btn.pack(side=tk.LEFT)
        self.card_status = tk.StringVar()
        ttk.Label(frm, textvariable=self.card_status, wraplength=290, font=('Segoe UI', 8)).pack(
            anchor=tk.W, pady=(2, 4))

        # Species DB (bundled — user can override with custom DB)
        ttk.Separator(frm, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=(2, 4))
        ttk.Label(frm, text="Species DB (16S):").pack(anchor=tk.W)
        sp_row = ttk.Frame(frm)
        sp_row.pack(fill=tk.X, pady=(0, 2))
        ttk.Entry(sp_row, textvariable=self.sp_db_var).pack(side=tk.LEFT, fill=tk.X, expand=True)
        ttk.Button(sp_row, text="...", width=3,
                   command=self._browse_sp_db).pack(side=tk.LEFT, padx=(3, 0))
        self.sp_status_lbl = ttk.Label(frm, text="  Bundled NCBI 16S DB",
                                        foreground='green', font=('Segoe UI', 8))
        self.sp_status_lbl.pack(anchor=tk.W)

    def _build_params(self, parent):
        frm = ttk.LabelFrame(parent, text="AMR Parameters", padding=8,
                             style='Section.TLabelframe')
        frm.pack(fill=tk.X, padx=6, pady=3)

        self.identity_var = tk.DoubleVar(value=DEFAULT_IDENTITY)
        self.qcovs_var    = tk.DoubleVar(value=DEFAULT_QCOVS)
        self.scovs_var    = tk.DoubleVar(value=DEFAULT_SCOVS)
        self.evalue_var   = tk.StringVar(value='1e-10')
        self.workers_var  = tk.IntVar(value=min(DEFAULT_WORKERS, os.cpu_count() or 4))
        self.mode_var     = tk.StringVar(value='auto')
        self.blastn_var   = tk.StringVar(value='blastn')

        def spin_row(lbl, var, lo, hi, inc=1.0):
            r = ttk.Frame(frm); r.pack(fill=tk.X, pady=2)
            ttk.Label(r, text=lbl, width=20, anchor=tk.W).pack(side=tk.LEFT)
            ttk.Spinbox(r, textvariable=var, from_=lo, to=hi,
                        increment=inc, width=9).pack(side=tk.LEFT)

        spin_row("Min Identity %:",  self.identity_var, 50,  100, 0.5)
        spin_row("Min Coverage %:",  self.qcovs_var,    0,   100, 1.0)
        spin_row("Gene Coverage %:", self.scovs_var,    0,   100, 1.0)

        r = ttk.Frame(frm); r.pack(fill=tk.X, pady=2)
        ttk.Label(r, text="E-value:", width=20, anchor=tk.W).pack(side=tk.LEFT)
        ttk.Entry(r, textvariable=self.evalue_var, width=11).pack(side=tk.LEFT)
        spin_row("Threads:", self.workers_var, 1, os.cpu_count() or 8, 1)

        mf = ttk.LabelFrame(frm, text="Search Mode", padding=4)
        mf.pack(fill=tk.X, pady=(6, 4))
        for val, lbl in [('auto', 'Auto-detect'), ('reads', 'Read mode'),
                          ('assembly', 'Assembly mode')]:
            ttk.Radiobutton(mf, text=lbl, variable=self.mode_var,
                            value=val).pack(anchor=tk.W)

        ttk.Separator(frm, orient=tk.HORIZONTAL).pack(fill=tk.X, pady=6)
        ttk.Label(frm, text="blastn path:").pack(anchor=tk.W)
        r2 = ttk.Frame(frm); r2.pack(fill=tk.X)
        ttk.Entry(r2, textvariable=self.blastn_var).pack(side=tk.LEFT, fill=tk.X, expand=True)
        ttk.Button(r2, text="...", width=3,
                   command=self._browse_blastn).pack(side=tk.LEFT, padx=(3, 0))

    def _build_run(self, parent):
        frm = ttk.Frame(parent)
        frm.pack(fill=tk.X, padx=6, pady=6)

        self.run_btn = ttk.Button(frm, text="Run Search + Speciation",
                                  style='Run.TButton', command=self._run_search)
        self.run_btn.pack(fill=tk.X, pady=(0, 4))

        self.open_btn = ttk.Button(frm, text="Open Reports Folder",
                                   command=self._open_reports, state=tk.DISABLED)
        self.open_btn.pack(fill=tk.X)

        self.progress = ttk.Progressbar(parent, mode='determinate', length=300)
        self.progress.pack(fill=tk.X, padx=6, pady=(8, 2))
        self.prog_label_var = tk.StringVar()
        ttk.Label(parent, textvariable=self.prog_label_var,
                  foreground='gray', font=('Segoe UI', 8)).pack(anchor=tk.W, padx=6)

    def _build_results(self, parent):
        self.nb = ttk.Notebook(parent)
        self.nb.pack(fill=tk.BOTH, expand=True)

        # Tab 1 — AMR Results
        tab1 = ttk.Frame(self.nb)
        self.nb.add(tab1, text="  AMR Results  ")

        self.amr_summary_var = tk.StringVar(value="No AMR results yet.")
        ttk.Label(tab1, textvariable=self.amr_summary_var,
                  font=('Segoe UI', 9, 'bold')).pack(anchor=tk.W, padx=6, pady=(6, 0))

        tf = ttk.Frame(tab1); tf.pack(fill=tk.BOTH, expand=True, padx=6, pady=4)
        cols = [h for h, _, _, _ in AMR_COL_DEFS]
        self.amr_tree = ttk.Treeview(tf, columns=cols, show='headings', selectmode='browse')
        for h, w, rj, _ in [(h, w, rj, k) for h, k, w, rj in AMR_COL_DEFS]:
            self.amr_tree.heading(h, text=h, command=lambda c=h: self._sort_amr(c))
            self.amr_tree.column(h, width=w, anchor=tk.E if rj else tk.W, stretch=True)
        vsb = ttk.Scrollbar(tf, orient=tk.VERTICAL,   command=self.amr_tree.yview)
        hsb = ttk.Scrollbar(tf, orient=tk.HORIZONTAL, command=self.amr_tree.xview)
        self.amr_tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)
        self.amr_tree.grid(row=0, column=0, sticky='nsew')
        vsb.grid(row=0, column=1, sticky='ns')
        hsb.grid(row=1, column=0, sticky='ew')
        tf.rowconfigure(0, weight=1); tf.columnconfigure(0, weight=1)
        for kw, color in DRUG_COLOR_MAP.items():
            self.amr_tree.tag_configure(kw, background=color, foreground='#111111')
        self.amr_tree.bind('<<TreeviewSelect>>', self._on_amr_select)

        df = ttk.LabelFrame(tab1, text="Selected hit", padding=4)
        df.pack(fill=tk.X, padx=6, pady=(0, 2))
        self.detail_text = tk.Text(df, height=4, state=tk.DISABLED,
                                   font=('Consolas', 9), wrap=tk.WORD,
                                   relief=tk.FLAT, bg=self.root.cget('bg'))
        self.detail_text.pack(fill=tk.X)

        bf = ttk.Frame(tab1); bf.pack(fill=tk.X, padx=6, pady=(0, 4))
        self.export_tsv_btn = ttk.Button(bf, text="Export TSV",
                                          command=self._export_tsv, state=tk.DISABLED)
        self.export_tsv_btn.pack(side=tk.LEFT, padx=(0, 4))
        self.export_xlsx_btn = ttk.Button(bf, text="Export Excel",
                                           command=self._export_xlsx, state=tk.DISABLED)
        self.export_xlsx_btn.pack(side=tk.LEFT)
        ttk.Button(bf, text="Clear", command=self._clear_amr).pack(side=tk.RIGHT)

        # Tab 2 — Speciation
        tab2 = ttk.Frame(self.nb)
        self.nb.add(tab2, text="  Speciation  ")

        self.sp_call_var = tk.StringVar(value="No speciation run yet.")
        call_frm = ttk.LabelFrame(tab2, text="Species Call", padding=8)
        call_frm.pack(fill=tk.X, padx=6, pady=6)
        ttk.Label(call_frm, textvariable=self.sp_call_var,
                  style='Call.TLabel').pack(anchor=tk.W)
        self.sp_conf_var = tk.StringVar()
        ttk.Label(call_frm, textvariable=self.sp_conf_var,
                  foreground='gray').pack(anchor=tk.W)

        sp_tf = ttk.Frame(tab2); sp_tf.pack(fill=tk.BOTH, expand=True, padx=6, pady=(0, 4))
        sp_cols = [h for h, _, _ in SPECIES_COL_DEFS]
        self.sp_tree = ttk.Treeview(sp_tf, columns=sp_cols, show='headings', selectmode='browse')
        for h, w, rj in SPECIES_COL_DEFS:
            self.sp_tree.heading(h, text=h, command=lambda c=h: self._sort_sp(c))
            self.sp_tree.column(h, width=w, anchor=tk.E if rj else tk.W, stretch=True)
        sp_vsb = ttk.Scrollbar(sp_tf, orient=tk.VERTICAL,   command=self.sp_tree.yview)
        sp_hsb = ttk.Scrollbar(sp_tf, orient=tk.HORIZONTAL, command=self.sp_tree.xview)
        self.sp_tree.configure(yscrollcommand=sp_vsb.set, xscrollcommand=sp_hsb.set)
        self.sp_tree.grid(row=0, column=0, sticky='nsew')
        sp_vsb.grid(row=0, column=1, sticky='ns')
        sp_hsb.grid(row=1, column=0, sticky='ew')
        sp_tf.rowconfigure(0, weight=1); sp_tf.columnconfigure(0, weight=1)

        sp_bf = ttk.Frame(tab2); sp_bf.pack(fill=tk.X, padx=6, pady=(0, 4))
        self.export_sp_btn = ttk.Button(sp_bf, text="Export Speciation TSV",
                                         command=self._export_sp_tsv, state=tk.DISABLED)
        self.export_sp_btn.pack(side=tk.LEFT)

        # Tab 3 — Summary
        tab3 = ttk.Frame(self.nb)
        self.nb.add(tab3, text="  Summary  ")
        self.summary_text = scrolledtext.ScrolledText(
            tab3, state=tk.DISABLED, wrap=tk.WORD, font=('Consolas', 10))
        self.summary_text.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)

        # Tab 4 — Log
        tab4 = ttk.Frame(self.nb)
        self.nb.add(tab4, text="  Log  ")
        self.log_text = scrolledtext.ScrolledText(
            tab4, state=tk.DISABLED, wrap=tk.WORD, font=('Consolas', 9))
        self.log_text.pack(fill=tk.BOTH, expand=True, padx=4, pady=4)
        ttk.Button(tab4, text="Clear Log",
                   command=self._clear_log).pack(anchor=tk.E, padx=4, pady=(0, 4))

    # ── auto-fill ─────────────────────────────────────────────────────────

    def _auto_fill_paths(self):
        for db in (_SRC / 'amr_db', _CARD_DB, _BASE / 'amr_db'):
            if db.with_suffix('.nin').is_file() or db.with_suffix('.ndb').is_file():
                self._select_card_db(db)
                break
        self.outdir_var.set(str(_REPORTS))

        blastn = _blast_tool('blastn')
        if sys.platform == 'win32' and blastn == 'blastn':
            installed = sorted(Path(r'C:\Program Files\NCBI').glob('blast-*/bin/blastn.exe'))
            if installed:
                blastn = str(installed[-1])
        self.blastn_var.set(blastn)

        # Species DB: bundled in _SRC/species_db (frozen) or project/species_db (source)
        sp_found = False
        for base in (_SRC, _BASE):
            sp_dir = base / 'species_db'
            if sp_dir.exists():
                for f in sp_dir.iterdir():
                    if f.suffix in ('.nin', '.ndb'):
                        self.sp_db_var.set(str(f.with_suffix('')))
                        sp_found = True
                        break
            if sp_found:
                break
        if sp_found:
            self.sp_status_lbl.configure(text="  Bundled NCBI 16S DB (ready)",
                                          foreground='green')
        else:
            self.sp_status_lbl.configure(text="  No 16S DB found — speciation disabled",
                                          foreground='gray')

    # ── browse callbacks ──────────────────────────────────────────────────

    def _select_card_db(self, db: Path):
        self.db_var.set(str(db))
        index = db.with_name(f'{db.name}_aro_index.tsv')
        self.index_var.set(str(index) if index.is_file() else '')
        if db == _CARD_DB:
            self.card_btn.configure(text=f'Use CARD {CARD_VERSION}')

    def _show_about(self):
        def version(db: Path, default: str) -> str:
            try:
                return db.with_name(f'{db.name}_version.txt').read_text(encoding='utf-8').strip()
            except OSError:
                return default

        card = version(_SRC / 'amr_db', f'{CARD_VERSION} available via setup')
        species = version(_SRC / 'species_db' / '16S_ribosomal_RNA', 'Version unavailable')
        selected_card = self.db_var.get().strip()
        current = version(Path(selected_card), 'Version unavailable') if selected_card else 'Awaiting setup'
        messagebox.showinfo('About AMRWin', '\n'.join([
            'AMRWin',
            f'CARD package data: {card}',
            f'CARD selected: {current}',
            f'NCBI 16S package data: {species}',
        ]), parent=self.root)

    def _after_first_map(self, event):
        if event.widget is self.root:
            self.root.unbind('<Map>', self._first_map_binding)
            self._check_card_version()
            self.root.after(180, self._offer_initial_setup)

    def _refresh_card_status(self, *_args):
        if self._latest_card is not None:
            selected = self.db_var.get().strip()
            self.card_status.set(card_version_status(Path(selected) if selected else None, self._latest_card))

    def _check_card_version(self):
        self._latest_card = None
        self.card_status.set('Checking CARD version…')
        self.card_check_btn.state(['disabled'])

        def check():
            try:
                latest = latest_card_version()
            except Exception as exc:
                self._queue.put({'kind': 'card_check_error', 'msg': str(exc)})
            else:
                self._queue.put({'kind': 'card_checked', 'version': latest})

        threading.Thread(target=check, daemon=True).start()

    def _offer_initial_setup(self):
        if not self.db_var.get():
            self._setup_card(initial=True)

    def _setup_card(self, *, initial=False):
        if self._card_dialog and self._card_dialog.winfo_exists():
            self._card_dialog.lift(self.root)
            return
        if self.run_btn.instate(['disabled']):
            return
        self._card_dialog = CardSetupDialog(self.root, self._start_card_setup, initial=initial)
        if not initial:
            self._start_card_setup()

    def _start_card_setup(self):
        self.card_btn.configure(state=tk.DISABLED)
        self.run_btn.configure(state=tk.DISABLED)
        self._card_dialog.begin()
        CardSetupWorker(self._queue).start()

    def _browse_input(self):
        p = filedialog.askopenfilename(
            title="Select input sequence file",
            filetypes=[("Sequence files", SEQUENCE_FILTERS), ("All files", "*")])
        if p: self.input_var.set(p)

    def _browse_db(self):
        p = filedialog.askopenfilename(
            title="Select any AMR BLAST DB file (e.g. amr_db.nin)",
            filetypes=[("BLAST DB", "*.nin *.ndb *.nhr *.nsq"), ("All files", "*.*")])
        if p:
            for ext in ('.nin', '.ndb', '.nhr', '.nsq', '.not', '.ntf', '.nto'):
                if p.endswith(ext): p = p[:-len(ext)]; break
            self.db_var.set(p)

    def _browse_index(self):
        p = filedialog.askopenfilename(title="Select ARO index TSV",
            filetypes=[("TSV", "*.tsv"), ("All files", "*.*")])
        if p: self.index_var.set(p)

    def _browse_outdir(self):
        p = filedialog.askdirectory(title="Select output directory")
        if p: self.outdir_var.set(p)

    def _browse_blastn(self):
        p = filedialog.askopenfilename(title="Select blastn executable",
            filetypes=[("Executable", "blastn.exe blastn *.exe"), ("All files", "*.*")])
        if p: self.blastn_var.set(p)

    def _browse_sp_db(self):
        p = filedialog.askopenfilename(
            title="Select species BLAST DB file (e.g. 16S_ribosomal_RNA.nin)",
            filetypes=[("BLAST DB", "*.nin *.ndb *.nhr"), ("All files", "*.*")])
        if p:
            for ext in ('.nin', '.ndb', '.nhr', '.nsq', '.not', '.ntf', '.nto'):
                if p.endswith(ext): p = p[:-len(ext)]; break
            self.sp_db_var.set(p)

    # ── run ───────────────────────────────────────────────────────────────

    def _run_search(self):
        inp = self.input_var.get().strip()
        db  = self.db_var.get().strip()
        if not inp:
            messagebox.showerror("Missing input", "Choose a sequence file or paste a direct URL.")
            return
        if not remote_input(inp):
            if '://' in inp:
                messagebox.showerror("Unsupported link", "Sequence links must start with http:// or https://.")
                return
            if not Path(inp).is_file():
                messagebox.showerror("File not found", f"Input file not found:\n{inp}")
                return
        if not db:
            messagebox.showerror("Missing AMR DB", f"Choose Set up CARD {CARD_VERSION} or select an AMR BLAST database.")
            return
        try:
            evalue = float(self.evalue_var.get())
        except ValueError:
            messagebox.showerror("Bad e-value", "E-value must be a number (e.g. 1e-10).")
            return

        outdir = Path(self.outdir_var.get().strip() or str(_REPORTS))
        stem   = report_stem(inp)
        params = {
            'input':          inp,
            'db':             db,
            'index':          self.index_var.get().strip() or None,
            'out':            str(outdir / f"{stem}_amr_hits.tsv"),
            'xlsx':           str(outdir / f"{stem}_amr_hits.xlsx"),
            'min_identity':   self.identity_var.get(),
            'min_qcovs':      self.qcovs_var.get(),
            'min_scovs':      self.scovs_var.get(),
            'evalue':         evalue,
            'workers':        self.workers_var.get(),
            'force_assembly': None if self.mode_var.get() == 'auto'
                              else (self.mode_var.get() == 'assembly'),
            'blastn_path':    self.blastn_var.get().strip() or 'blastn',
            'sp_db':          self.sp_db_var.get().strip(),
        }

        self._clear_amr()
        self._clear_sp()
        self._clear_log()
        self.run_btn.configure(state=tk.DISABLED)
        self.open_btn.configure(state=tk.DISABLED)
        self.progress.configure(mode='indeterminate')
        self.progress.start(12)
        self.prog_label_var.set("Starting...")
        self._last_out  = params['out']
        self._last_xlsx = params['xlsx']
        SearchWorker(params, self._queue).start()

    def _open_reports(self):
        outdir = self.outdir_var.get().strip() or str(_REPORTS)
        if sys.platform == 'win32':
            os.startfile(outdir)
        else:
            subprocess.Popen(['xdg-open', outdir], env=_tool_env('xdg-open'))

    # ── queue ─────────────────────────────────────────────────────────────

    def _poll_queue(self):
        try:
            while True:
                self._handle_msg(self._queue.get_nowait())
        except queue.Empty:
            pass
        self.root.after(80, self._poll_queue)

    def _handle_msg(self, msg: dict):
        k = msg['kind']

        if k == 'log':
            self._log(msg['msg'])
        elif k == 'status':
            self._status_var.set(msg['msg'])
        elif k == 'progress':
            self._update_progress(msg['value'], msg.get('msg', ''))
        elif k == 'done':
            self._on_amr_done(msg)
        elif k == 'error':
            self._on_error(msg['msg'])
        elif k == 'card_checked':
            self._latest_card = msg['version']
            self.card_check_btn.state(['!disabled'])
            self._refresh_card_status()
        elif k == 'card_check_error':
            self.card_check_btn.state(['!disabled'])
            self.card_status.set('Could not check the latest CARD version.')
            self._log(f"CARD version check failed: {msg['msg']}")
        elif k == 'card_progress':
            self._card_dialog.update_progress(msg['value'], msg['msg'])
        elif k in ('card_done', 'card_error'):
            self.card_btn.configure(state=tk.NORMAL)
            self.run_btn.configure(state=tk.NORMAL)
            if k == 'card_done':
                self._select_card_db(_CARD_DB)
                self._status_var.set(f'CARD {CARD_VERSION} ready')
                self._card_dialog.ready()
                self._log(f'CARD database ready: {_CARD_DB}')
            else:
                self._status_var.set('CARD setup failed')
                self._card_dialog.failed(msg['msg'])
                self._log(f"CARD setup failed: {msg['msg']}")

        elif k == 'sp_log':
            self._log(msg['msg'])
        elif k == 'sp_status':
            self._status_var.set(msg['msg'])
        elif k == 'sp_progress':
            self._update_progress(msg['value'], msg.get('msg', ''))
        elif k == 'sp_done':
            self._on_sp_done(msg)
        elif k == 'sp_error':
            self._on_error(msg['msg'])


    def _update_progress(self, val, text=''):
        self.prog_label_var.set(text)
        if val == -1:
            if self.progress['mode'] != 'indeterminate':
                self.progress.configure(mode='indeterminate')
                self.progress.start(12)
        else:
            self.progress.stop()
            self.progress.configure(mode='determinate', value=val)

    # ── AMR done ──────────────────────────────────────────────────────────

    def _on_amr_done(self, msg: dict):
        self._update_progress(100, "AMR search done")
        results = msg['results']
        total   = msg['total']
        self._results = results
        self._last_n  = total

        self._populate_amr_tree(results, msg.get('assembly_mode', False))
        hits_w = len({r['Query'] for r in results})
        genes  = len({r['Gene']  for r in results})
        sumtxt = (f"{len(results)} AMR hits  |  "
                  f"{hits_w:,}/{total:,} seqs matched  |  {genes} unique genes")
        self.amr_summary_var.set(sumtxt)
        self._status_var.set(sumtxt)
        self._log(sumtxt)
        self._build_summary_tab(results, total)
        self.open_btn.configure(state=tk.NORMAL)
        if results:
            self.export_tsv_btn.configure(state=tk.NORMAL)
            self.export_xlsx_btn.configure(state=tk.NORMAL)

        if not msg['speciation']:
            self.run_btn.configure(state=tk.NORMAL)
            if not results:
                messagebox.showinfo("No hits",
                                    "No AMR hits found above thresholds.\n"
                                    "Try lowering Min Identity % or Min Coverage %.")

    # ── Speciation done ───────────────────────────────────────────────────

    def _on_sp_done(self, msg: dict):
        self._update_progress(100, "Speciation done")
        self.run_btn.configure(state=tk.NORMAL)

        hits = msg.get('hits', [])
        self._populate_sp_tab(hits)
        self._build_summary_tab(self._results, self._last_n)
        matched = len({hit['qseqid'] for hit in hits})
        self._status_var.set(f"16S search complete — {matched:,}/{self._last_n:,} input sequences matched")
        self._log(f"16S search: {matched:,} input sequences matched")
        self.nb.select(1)  # switch to Speciation tab

    # ── Error ─────────────────────────────────────────────────────────────

    def _on_error(self, msg: str):
        self._update_progress(0, "Error")
        self.run_btn.configure(state=tk.NORMAL)
        self._status_var.set("Error — see Log tab")
        self._log("ERROR: " + msg)
        messagebox.showerror("Error", msg[:500])

    # ── AMR tree display ──────────────────────────────────────────────────

    def _populate_amr_tree(self, results: list[dict], assembly_mode: bool):
        for item in self.amr_tree.get_children():
            self.amr_tree.delete(item)
        cov_key = 'Gene Coverage %' if assembly_mode else 'Query Coverage %'
        for r in results:
            dc    = r['Drug Class']
            dcs   = dc.split(';')[0].strip() if ';' in dc else dc
            tag   = tag_for(dc)
            vals  = (r['Gene'], dcs, r['AMR Gene Family'], r['Resistance Mechanism'],
                     f"{r['Identity %']:.1f}", f"{r[cov_key]:.1f}",
                     f"{r['E-value']:.1e}", f"{r['Bitscore']:.0f}", r['Query'])
            self.amr_tree.insert('', tk.END, values=vals, tags=(tag,) if tag else ())

    def _sort_amr(self, col: str):
        items = [(self.amr_tree.set(k, col), k) for k in self.amr_tree.get_children()]
        rev   = (self._amr_sort_col == col) and not self._amr_sort_rev
        try:    items.sort(key=lambda t: float(t[0]), reverse=rev)
        except: items.sort(key=lambda t: t[0].lower(), reverse=rev)
        for i, (_, k) in enumerate(items): self.amr_tree.move(k, '', i)
        self._amr_sort_col = col; self._amr_sort_rev = rev
        for h, _, _, _ in AMR_COL_DEFS:
            arrow = (' v' if rev else ' ^') if h == col else ''
            self.amr_tree.heading(h, text=h.rstrip(' ^v') + arrow,
                                  command=lambda c=h: self._sort_amr(c))

    def _on_amr_select(self, _event):
        sel = self.amr_tree.selection()
        if not sel: return
        idx = self.amr_tree.index(sel[0])
        if idx < len(self._results):
            r = self._results[idx]
            txt = (f"Gene: {r['Gene']}  |  ARO: {r['ARO Accession']}\n"
                   f"Drug Class: {r['Drug Class']}\n"
                   f"Family: {r['AMR Gene Family']}  |  Mechanism: {r['Resistance Mechanism']}\n"
                   f"Identity: {r['Identity %']:.1f}%  |  "
                   f"Q.Cov: {r['Query Coverage %']:.1f}%  |  "
                   f"Gene Cov: {r['Gene Coverage %']:.1f}%  |  "
                   f"E-value: {r['E-value']:.2e}  |  Bitscore: {r['Bitscore']:.0f}\n"
                   f"Query: {r['Query']}")
            self.detail_text.configure(state=tk.NORMAL)
            self.detail_text.delete('1.0', tk.END)
            self.detail_text.insert(tk.END, txt)
            self.detail_text.configure(state=tk.DISABLED)

    # ── Speciation tab display ────────────────────────────────────────────

    def _populate_sp_tab(self, hits: list[dict]):
        for item in self.sp_tree.get_children():
            self.sp_tree.delete(item)

        if not hits:
            self.sp_call_var.set("No species hits above threshold")
            self.sp_conf_var.set("")
            return

        rows = rank_species_candidates(hits)
        candidates_per_query = Counter(hit['qseqid'] for hit in hits)
        self._sp_hits = []

        for rank, (sp, sp_hits) in enumerate(rows, start=1):
            self._sp_hits.extend({**hit, 'rank': rank} for hit in sp_hits)
            idents = [h['pident'] for h in sp_hits]
            covs   = [h['ref_cov'] for h in sp_hits]
            top = sp_hits[0]
            vals   = (rank, sp, len(sp_hits), f"{top['bitscore']:.1f}",
                      f"{sum(idents)/len(idents):.1f}",
                      f"{min(idents):.1f}",
                      f"{max(idents):.1f}",
                      f"{sum(covs)/len(covs):.1f}",
                      top['stitle'][:80])
            self.sp_tree.insert('', tk.END, values=vals)

        top_sp, top_hits_list = rows[0]
        tied = len(rows) > 1 and len(rows[1][1]) == len(top_hits_list)
        unique_support = any(candidates_per_query[h['qseqid']] == 1 for h in top_hits_list)
        self.sp_call_var.set('Ambiguous 16S match' if tied or not unique_support else f'Closest 16S match: {top_sp}')
        self.sp_conf_var.set(
            f"{len(candidates_per_query):,}/{self._last_n:,} input sequences matched  |  "
            f"Candidate species: {len(rows):,}"
        )

        if self.export_sp_btn:
            self.export_sp_btn.configure(state=tk.NORMAL)

    def _sort_sp(self, col: str):
        items = [(self.sp_tree.set(k, col), k) for k in self.sp_tree.get_children()]
        rev   = (self._sp_sort_col == col) and not self._sp_sort_rev
        try:    items.sort(key=lambda t: float(t[0]), reverse=rev)
        except: items.sort(key=lambda t: t[0].lower(), reverse=rev)
        for i, (_, k) in enumerate(items): self.sp_tree.move(k, '', i)
        self._sp_sort_col = col; self._sp_sort_rev = rev

    # ── Summary tab ───────────────────────────────────────────────────────

    def _build_summary_tab(self, results: list[dict], total: int):
        if not results: return
        hits_w = len({r['Query'] for r in results})
        genes  = len({r['Gene']  for r in results})
        dc_cnt: Counter = Counter()
        for r in results:
            for dc in r['Drug Class'].split(';'):
                dc = dc.strip()
                if dc and dc != '—': dc_cnt[dc] += 1
        mech_cnt: Counter = Counter(r['Resistance Mechanism'] for r in results)

        lines = ['=' * 52, '  AMR SEARCH SUMMARY', '=' * 52,
                 f'  Sequences searched : {total:>10,}',
                 f'  Seqs with hits     : {hits_w:>10,}  ({100*hits_w/max(total,1):.2f}%)',
                 f'  Total AMR hits     : {len(results):>10,}',
                 f'  Unique genes       : {genes:>10}',
                 f'  Drug classes       : {len(dc_cnt):>10}',
                 '', '  Drug Class Breakdown:', '  ' + '-' * 48]
        for dc, cnt in sorted(dc_cnt.items(), key=lambda x: -x[1]):
            pct = 100 * cnt / max(len(results), 1)
            lines.append(f'  {dc:<38} {cnt:>4}  ({pct:4.1f}%)')
        lines += ['', '  Top Resistance Mechanisms:', '  ' + '-' * 48]
        for mech, cnt in mech_cnt.most_common(10):
            lines.append(f'  {mech:<38} {cnt:>4}')

        sp_call = self.sp_call_var.get()
        if sp_call and 'No' not in sp_call:
            lines += ['', '  Species Identification:', '  ' + '-' * 48,
                      f'  {sp_call}',
                      f'  {self.sp_conf_var.get()}']

        self.summary_text.configure(state=tk.NORMAL)
        self.summary_text.delete('1.0', tk.END)
        self.summary_text.insert(tk.END, '\n'.join(lines))
        self.summary_text.configure(state=tk.DISABLED)

    # ── export ────────────────────────────────────────────────────────────

    def _export_tsv(self):
        if not self._results: return
        p = filedialog.asksaveasfilename(defaultextension='.tsv',
            filetypes=[("TSV", "*.tsv"), ("All files", "*.*")],
            initialfile=Path(self._last_out).name if self._last_out else "amr_hits.tsv")
        if p: write_tsv(self._results, Path(p)); self._log(f"TSV: {p}")

    def _export_xlsx(self):
        if not self._results: return
        p = filedialog.asksaveasfilename(defaultextension='.xlsx',
            filetypes=[("Excel", "*.xlsx"), ("All files", "*.*")],
            initialfile=Path(self._last_xlsx).name if self._last_xlsx else "amr_hits.xlsx")
        if p: write_xlsx(self._results, Path(p), self._last_n); self._log(f"Excel: {p}")

    def _export_sp_tsv(self):
        if not self._sp_hits: return
        p = filedialog.asksaveasfilename(defaultextension='.tsv',
            filetypes=[("TSV", "*.tsv"), ("All files", "*.*")],
            initialfile="species_hits.tsv")
        if not p: return
        with open(p, 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=['qseqid', 'rank', 'species', 'pident', 'qcovs', 'ref_cov',
                                               'evalue', 'bitscore', 'stitle'],
                               delimiter='\t')
            w.writeheader()
            w.writerows({k: h[k] for k in w.fieldnames} for h in self._sp_hits)
        self._log(f"Species TSV: {p}")

    # ── clear ─────────────────────────────────────────────────────────────

    def _clear_amr(self):
        self._results = []
        for item in self.amr_tree.get_children(): self.amr_tree.delete(item)
        self.amr_summary_var.set("No AMR results yet.")
        self.detail_text.configure(state=tk.NORMAL)
        self.detail_text.delete('1.0', tk.END)
        self.detail_text.configure(state=tk.DISABLED)
        self.export_tsv_btn.configure(state=tk.DISABLED)
        self.export_xlsx_btn.configure(state=tk.DISABLED)
        self.summary_text.configure(state=tk.NORMAL)
        self.summary_text.delete('1.0', tk.END)
        self.summary_text.configure(state=tk.DISABLED)

    def _clear_sp(self):
        self._sp_hits = []
        for item in self.sp_tree.get_children(): self.sp_tree.delete(item)
        self.sp_call_var.set("No speciation run yet.")
        self.sp_conf_var.set("")
        self.export_sp_btn.configure(state=tk.DISABLED)

    def _clear_log(self):
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.delete('1.0', tk.END)
        self.log_text.configure(state=tk.DISABLED)

    def _log(self, msg: str):
        self.log_text.configure(state=tk.NORMAL)
        self.log_text.insert(tk.END, f"[{time.strftime('%H:%M:%S')}] {msg}\n")
        self.log_text.see(tk.END)
        self.log_text.configure(state=tk.DISABLED)


# ── entry point ───────────────────────────────────────────────────────────────

def main():
    root = tk.Tk()
    try:
        root.iconbitmap(default='')
    except Exception:
        pass
    AMRSearchApp(root, sys.argv[1] if len(sys.argv) > 1 else '')
    root.mainloop()


if __name__ == '__main__':
    main()
