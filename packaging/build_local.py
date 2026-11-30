"""Install the build dependencies and package AMRWin with current databases for local use."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    if sys.platform == 'win32':
        nsis = Path(os.environ.get('ProgramFiles(x86)', r'C:\Program Files (x86)')) / 'NSIS' / 'makensis.exe'
        makensis = shutil.which('makensis') or nsis
        if not Path(makensis).is_file():
            raise SystemExit('Install NSIS to build the portable Windows EXE.')
        package = [makensis, 'AMRSearch.nsi']
    elif sys.platform == 'linux':
        package = ['bash', 'packaging/linux/build_appimage.sh']
    else:
        raise SystemExit('Local builds are available for Windows and Linux x86-64.')

    commands = [
        [sys.executable, '-m', 'pip', 'install', '-r', 'requirements.txt', 'pyinstaller==6.19.0'],
        [sys.executable, 'packaging/prepare_bundle.py', '--local'],
        [sys.executable, '-m', 'PyInstaller', '--noconfirm', 'amr_search_gui.spec'],
        package,
    ]
    for cmd in commands:
        subprocess.run(cmd, cwd=ROOT, check=True)


if __name__ == '__main__':
    main()
