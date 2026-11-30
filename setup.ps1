# setup.ps1 - Windows setup for AMR Search GUI
# Run once: powershell -ExecutionPolicy Bypass -File setup.ps1

param([switch]$BuildApp)

Write-Host ""
Write-Host "=================================================="
Write-Host "   AMR Search GUI - Windows Setup" -ForegroundColor Cyan
Write-Host "=================================================="
Write-Host ""

# 1. Check Python
# Determine which Python command works (py launcher preferred over windows store alias)
$pythonExe = $null
foreach ($candidate in @("py", "python")) {
    $test = & $candidate --version 2>&1
    if ($LASTEXITCODE -eq 0 -and $test -match "Python 3") {
        $pythonExe = $candidate
        break
    }
}

if (-not $pythonExe) {
    Write-Host "[ERROR] Python 3 not found." -ForegroundColor Red
    Write-Host "  Download Python 3.10+ from https://www.python.org/downloads/" -ForegroundColor Yellow
    Write-Host "  During install, check the box: Add Python to PATH" -ForegroundColor Yellow
    exit 1
}

$pyver = & $pythonExe --version 2>&1
Write-Host "[OK] $pyver (using: $pythonExe)" -ForegroundColor Green

# 2. Create virtual environment
Write-Host ""
if (-not (Test-Path ".venv")) {
    Write-Host "Creating virtual environment (.venv)..." -ForegroundColor Yellow
    & $pythonExe -m venv .venv
    if ($LASTEXITCODE -ne 0) {
        Write-Host "[ERROR] Failed to create venv." -ForegroundColor Red
        exit 1
    }
    Write-Host "[OK] Virtual environment created." -ForegroundColor Green
} else {
    Write-Host "[OK] Virtual environment already exists." -ForegroundColor Green
}

# 3. Fix Tcl/Tk path for tkinter inside venv
$tclBase = "$env:LOCALAPPDATA\Programs\Python\Python313\tcl"
if (Test-Path "$tclBase\tcl8.6") {
    [System.Environment]::SetEnvironmentVariable("TCL_LIBRARY", "$tclBase\tcl8.6", "User")
    [System.Environment]::SetEnvironmentVariable("TK_LIBRARY",  "$tclBase\tk8.6",  "User")
    Write-Host "[OK] TCL_LIBRARY set for tkinter." -ForegroundColor Green
} else {
    # Try Python 3.12 or other versions
    $tclDirs = Get-ChildItem "$env:LOCALAPPDATA\Programs\Python" -Directory -ErrorAction SilentlyContinue |
               ForEach-Object { Get-ChildItem $_.FullName -Filter "tcl" -Directory -ErrorAction SilentlyContinue } |
               Where-Object { Test-Path "$($_.FullName)\tcl8.6" } |
               Select-Object -First 1
    if ($tclDirs) {
        [System.Environment]::SetEnvironmentVariable("TCL_LIBRARY", "$($tclDirs.FullName)\tcl8.6", "User")
        [System.Environment]::SetEnvironmentVariable("TK_LIBRARY",  "$($tclDirs.FullName)\tk8.6",  "User")
        Write-Host "[OK] TCL_LIBRARY set: $($tclDirs.FullName)\tcl8.6" -ForegroundColor Green
    } else {
        Write-Host "[WARN] Could not find Tcl directory. Tkinter may not work in venv." -ForegroundColor Yellow
        Write-Host "       Use run_gui.bat which sets paths automatically." -ForegroundColor Yellow
    }
}

# 4. Install Python packages
Write-Host ""
Write-Host "Installing Python packages..." -ForegroundColor Yellow

& .\.venv\Scripts\pip.exe install -r requirements.txt

if ($LASTEXITCODE -ne 0) {
    Write-Host "[ERROR] pip install failed." -ForegroundColor Red
    exit 1
}
Write-Host "[OK] Python packages installed." -ForegroundColor Green

if ($BuildApp) {
    & .\.venv\Scripts\python.exe packaging\build_local.py
    exit $LASTEXITCODE
}

# 5. Check BLAST+
Write-Host ""
$blastn = Get-Command blastn -ErrorAction SilentlyContinue
if ($blastn) {
    Write-Host "[OK] BLAST+ found: $($blastn.Source)" -ForegroundColor Green
} else {
    $blastExe = Get-ChildItem "C:\Program Files\NCBI" -Recurse -Filter "blastn.exe" `
                -ErrorAction SilentlyContinue | Select-Object -First 1
    if ($blastExe) {
        Write-Host "[OK] BLAST+ found at: $($blastExe.FullName)" -ForegroundColor Green
        Write-Host "     Note: not on PATH. Enter the full path in the GUI blastn field." -ForegroundColor Yellow
    } else {
        Write-Host "[MISSING] BLAST+ not found." -ForegroundColor Yellow
        Write-Host ""
        Write-Host "  To install BLAST+:" -ForegroundColor Cyan
        Write-Host "    1. Go to: https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/"
        Write-Host "    2. Download: ncbi-blast-*+-x64-win64.exe"
        Write-Host "    3. Run the installer (it adds blastn.exe to PATH)"
        Write-Host "    4. Restart your terminal, then re-run this script"
        Write-Host ""
        Write-Host "  OR: In the GUI, use the [...] button next to blastn path" -ForegroundColor Cyan
        Write-Host "      to browse to blastn.exe manually." -ForegroundColor Cyan
    }
}

# 6. Done
Write-Host ""
Write-Host "=================================================="
Write-Host "  Setup complete!" -ForegroundColor Green
Write-Host ""
Write-Host "  Launch the GUI by double-clicking:" -ForegroundColor White
Write-Host "    run_gui.bat" -ForegroundColor Yellow
Write-Host "  or from PowerShell:" -ForegroundColor White
Write-Host "    .\.venv\Scripts\python.exe amr_search_gui.py" -ForegroundColor Yellow
Write-Host "=================================================="
Write-Host ""
