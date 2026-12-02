#!/usr/bin/env bash
# Build convertf from AdmixTools 8.0.2 (DReichLab/AdmixTools, tag v8.0.2),
# the reference the convertf, format and family-data goldens run. Needs
# libgsl-dev and libopenblas-dev. Usage: build-convertf.sh DEST
set -euo pipefail
dest=$1
commit=b10ddcfdf43792125052c8bc8b8a96cf5335eb56
if [ -x "$dest/convertf" ]; then
    exit 0
fi
src=$(mktemp -d)
git -C "$src" init -q
git -C "$src" fetch -q --depth 1 https://github.com/DReichLab/AdmixTools.git "$commit"
git -C "$src" checkout -q FETCH_HEAD
(cd "$src/src" && make convertf)
mkdir -p "$dest"
cp "$src/src/convertf" "$dest/convertf"
