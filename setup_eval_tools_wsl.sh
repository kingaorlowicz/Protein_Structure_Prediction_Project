#!/usr/bin/env bash
# Instalacja narzędzi ewaluacyjnych wymaganych w projekcie:
#   1. TM-score (https://zhanggroup.org/TM-score/) -> RMSD, TM-score, GDT_TS
#   2. OpenStructure (https://openstructure.org/)  -> lDDT (CA-only)
#
# Uruchomienie na Windowsie (z głównego folderu repozytorium w PowerShellu):
#   wsl bash setup_eval_tools_wsl.sh
# Uruchomienie na Linuxie:
#   bash setup_eval_tools_wsl.sh

set -euo pipefail

export MAMBA_ROOT_PREFIX="$HOME/.local/share/mamba"
mkdir -p "$HOME/.local/bin" "$HOME/.local/src" "$MAMBA_ROOT_PREFIX"

echo "[1/3] Sprawdzanie / kompilacja TM-score (zhanggroup.org)..."
if [ ! -x "$HOME/.local/bin/TMscore" ]; then
    if ! command -v g++ >/dev/null 2>&1; then
        echo "Brak kompilatora g++. Zainstaluj go w Ubuntu poleceniem: sudo apt update && sudo apt install -y g++ curl python3"
        exit 1
    fi
    curl -fL "https://zhanggroup.org/TM-score/TMscore.cpp" -o "$HOME/.local/src/TMscore.cpp"
    g++ -O3 -ffast-math -lm -o "$HOME/.local/bin/TMscore" "$HOME/.local/src/TMscore.cpp"
fi
echo "TMscore gotowy: $HOME/.local/bin/TMscore"

echo "[2/3] Sprawdzanie / instalacja micromamba..."
if [ ! -x "$HOME/.local/bin/micromamba" ]; then
    curl -fL "https://micro.mamba.pm/api/micromamba/linux-64/latest" -o "$HOME/.local/src/micromamba.tar.bz2"
    python3 -c "
import os, stat, tarfile
home = os.path.expanduser('~')
with tarfile.open(f'{home}/.local/src/micromamba.tar.bz2', 'r:bz2') as tf:
    data = tf.extractfile('bin/micromamba').read()
dest = f'{home}/.local/bin/micromamba'
with open(dest, 'wb') as f:
    f.write(data)
os.chmod(dest, os.stat(dest).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
"
fi

echo "[3/3] Sprawdzanie / instalacja OpenStructure (bioconda::openstructure)..."
if [ ! -x "$MAMBA_ROOT_PREFIX/envs/ost/bin/ost" ]; then
    "$HOME/.local/bin/micromamba" create -y -n ost -c conda-forge -c bioconda --channel-priority strict openstructure
fi
ln -sf "$MAMBA_ROOT_PREFIX/envs/ost/bin/ost" "$HOME/.local/bin/ost"

echo "Gotowe! Narzędzia TMscore oraz OpenStructure (ost) są zainstalowane."
