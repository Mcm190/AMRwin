#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
appdir="$(mktemp -d "$PWD/build/AMRWin.AppDir.XXXXXX")"
trap 'rm -rf -- "$appdir"' EXIT

cp -a dist/AMRSearch/. "$appdir/"
cp packaging/linux/amrwin.{desktop,svg} "$appdir/"
ln -s AMRSearch "$appdir/AppRun"

appimagetool="$PWD/build/downloads/appimagetool-1.9.1-x86_64.AppImage"
if [[ ! -f "$appimagetool" ]]; then
    mkdir -p "$(dirname "$appimagetool")"
    curl -fsSL --retry 3 \
        https://github.com/AppImage/appimagetool/releases/download/1.9.1/appimagetool-x86_64.AppImage \
        -o "$appimagetool.part"
    mv "$appimagetool.part" "$appimagetool"
fi
echo "ed4ce84f0d9caff66f50bcca6ff6f35aae54ce8135408b3fa33abfc3cb384eb0  $appimagetool" | sha256sum --check
chmod +x "$appimagetool"

ARCH=x86_64 "$appimagetool" --appimage-extract-and-run --no-appstream \
    "$appdir" dist/AMRWin-x86_64.AppImage
