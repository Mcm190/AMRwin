from pathlib import Path

from PyInstaller.utils.hooks import collect_data_files

bundle = Path(SPECPATH) / 'build' / 'bundle'
if not (bundle / 'species_db').is_dir():
    raise SystemExit('Run packaging/prepare_bundle.py before PyInstaller.')

a = Analysis(
    ['amr_search_gui.py'],
    binaries=[(str(bundle / 'bin' / '*'), 'bin')],
    datas=[
        (str(bundle / 'species_db'), 'species_db'),
        (str(bundle / 'licenses'), 'licenses'),
    ] + [(str(file), '.') for file in sorted((bundle / 'card_db').glob('amr_db*'))]
      + collect_data_files('Bio'),
    excludes=['matplotlib', 'scipy', 'pandas', 'PIL', 'cv2', 'PyQt5', 'wx'],
)

pyz = PYZ(a.pure)
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name='AMRSearch', console=False, upx=False)
coll = COLLECT(exe, a.binaries, a.datas, name='AMRSearch', upx=False)
