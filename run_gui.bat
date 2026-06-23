@echo off
cd /d "%~dp0"

:: Tcl/Tk paths so tkinter works inside the venv
set TCL_LIBRARY=%LOCALAPPDATA%\Programs\Python\Python313\tcl\tcl8.6
set TK_LIBRARY=%LOCALAPPDATA%\Programs\Python\Python313\tcl\tk8.6

:: Add BLAST+ to PATH if not already there
set BLAST_BIN=C:\Program Files\NCBI\blast-2.17.0+\bin
if exist "%BLAST_BIN%\blastn.exe" set PATH=%BLAST_BIN%;%PATH%

if exist ".venv\Scripts\python.exe" (
    .venv\Scripts\python.exe amr_search_gui.py
) else (
    py amr_search_gui.py
)
