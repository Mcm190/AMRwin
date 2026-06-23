# amr_search_gui.spec — PyInstaller ONEDIR build (NSIS will wrap into single exe)

from PyInstaller.utils.hooks import collect_data_files

block_cipher = None
bio_datas = collect_data_files('Bio')

a = Analysis(
    ['amr_search_gui.py'],
    pathex=['.'],
    binaries=[
        (r'bin\blastn.exe',      'bin'),
        (r'bin\blastdbcmd.exe',  'bin'),
        (r'bin\ncbi-vdb-md.dll', 'bin'),
        (r'bin\nghttp2.dll',     'bin'),
    ],
    datas=[
        ('amr_db.ndb',           '.'),
        ('amr_db.nhr',           '.'),
        ('amr_db.nin',           '.'),
        ('amr_db.not',           '.'),
        ('amr_db.nsq',           '.'),
        ('amr_db.ntf',           '.'),
        ('amr_db.nto',           '.'),
        ('amr_db_aro_index.tsv', '.'),
        (r'species_db\16S_ribosomal_RNA.ndb', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nhr', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nin', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nnd', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nni', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nog', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nos', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.not', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nsq', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.ntf', 'species_db'),
        (r'species_db\16S_ribosomal_RNA.nto', 'species_db'),
        ('amr_search.py', '.'),
    ] + bio_datas,
    hiddenimports=[
        'Bio', 'Bio.SeqIO', 'Bio.SeqRecord', 'Bio.Seq',
        'openpyxl', 'openpyxl.styles', 'openpyxl.utils',
        'openpyxl.formatting.rule', 'openpyxl.chart',
        'rich', 'tqdm',
    ],
    hookspath=[],
    runtime_hooks=[],
    excludes=['matplotlib', 'scipy', 'pandas', 'PIL', 'cv2', 'PyQt5', 'wx'],
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='AMRSearch',
    debug=False,
    strip=False,
    upx=True,
    console=False,
    icon=None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='AMRSearch',
)
