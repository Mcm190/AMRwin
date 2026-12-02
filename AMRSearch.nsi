; AMRSearch.nsi — Portable self-extracting installer
; Extracts all app files into the same folder as this exe, then launches the app.
; No admin rights required. No registry entries. No Start Menu entries.
; To rebuild: makensis AMRSearch.nsi

Unicode true
SetCompressor /SOLID lzma
!include FileFunc.nsh

!define APPNAME   "AMR Search"
!define APPEXE    "AMRSearch.exe"
!define BUILDDIR  "dist\AMRSearch"
!define OUTFILE   "dist\AMRSearch_portable.exe"

Name            "${APPNAME}"
OutFile         "${OUTFILE}"
InstallDir      "$EXEDIR"          ; extract to the folder containing this exe
RequestExecutionLevel user         ; no admin required
ShowInstDetails nevershow
SilentInstall   silent             ; no install wizard — just extract and run

Section "Extract"
    SetOutPath "$INSTDIR"
    File /r "${BUILDDIR}\*.*"
SectionEnd

Section "Launch"
    SetOutPath "$INSTDIR"
    ${GetParameters} $0
    Exec '"$INSTDIR\${APPEXE}" $0'
SectionEnd
