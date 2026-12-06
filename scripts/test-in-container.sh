#!/bin/bash
# Portability proof: inside a stock python:3.12-slim container (no dl2025 venv, no
# Lmod modules, no cluster fixups), build a venv from LOCAL SOURCE ONLY — stancounts
# + eca-pp via `pip install <dir>` — and run the same acceptance suite run.sh runs
# natively. Third-party deps (numpy/scipy/h5py/anndata) come from PyPI wheels, and
# brisc and eca-harmony from releases of our repositories (see below).
#
#   bash scripts/test-in-container.sh [image.sif]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SIF="${1:-${ECA_SIF:-/home/groups/lei/chensj16/eca/images/base/python312-slim.sif}}"
STANCOUNTS_SRC="${STANCOUNTS_SRC:-/home/groups/lei/chensj16/eca/src/stancounts}"
STANGENE_SRC="${STANGENE_SRC:-/home/groups/lei/chensj16/eca/src/stangene}"
PIP_CACHE="${PIP_CACHE:-$SCRATCH/pip-cache}"
# Our build of brisc (see pyproject.toml): the wheel published as a release of our fork github.com/chansigit/brisc,
# with the sha256 pip checks. BRISC_WHEEL=<file> installs a local copy of the same wheel instead.
BRISC_WHEEL="${BRISC_WHEEL:-https://github.com/chansigit/brisc/releases/download/wheel-0.2.7.dev6-gf7b9812/brisc-0.2.7.dev6%2Bgf7b9812-cp312-cp312-manylinux_2_39_x86_64.whl#sha256=d4bf4e1538ab2d1f187a336c1ad0eaad9e8fb4f93ea6514e5f73d4f0756bd42e}"
BIND=/scratch,/home/users
# eca-harmony, the probe's Harmony (0.6.4): the prebuilt cp312 wheel of its release v0.2.4 (0.6.10); ECA_HARMONY_WHEEL=<file> likewise.
ECA_HARMONY_WHEEL="${ECA_HARMONY_WHEEL:-https://github.com/chansigit/eca-harmony/releases/download/v0.2.4/eca_harmony-0.2.4-cp312-cp312-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl#sha256=73b0b1c240a42c7ac6f487ad3f82bb132674e1053f3eb7c2c0be873e03768240}"
if [ -f "$BRISC_WHEEL" ]; then BIND="$BIND,$(dirname "$BRISC_WHEEL")"; fi
if [ -f "$ECA_HARMONY_WHEEL" ]; then BIND="$BIND,$(dirname "$ECA_HARMONY_WHEEL")"; fi

# --cleanenv: no host env leaks in (PYTHONPATH etc.) — the point is purity.
exec apptainer exec --cleanenv \
    -B "$BIND" \
    --env REPO="$REPO",STANCOUNTS_SRC="$STANCOUNTS_SRC",STANGENE_SRC="$STANGENE_SRC",PIP_CACHE="$PIP_CACHE",BRISC_WHEEL="$BRISC_WHEEL",ECA_HARMONY_WHEEL="$ECA_HARMONY_WHEEL" \
    "$SIF" bash -c '
  set -euo pipefail
  echo "[container] $(python --version) @ $(cat /etc/os-release | grep PRETTY | cut -d= -f2)"
  python -m venv --clear "$REPO/.ctr-venv"
  V="$REPO/.ctr-venv/bin"
  echo "[container] pip install from local sources, brisc from $BRISC_WHEEL, eca-harmony from $ECA_HARMONY_WHEEL ..."
  "$V/pip" install -q --cache-dir "$PIP_CACHE" \
      "$BRISC_WHEEL" "$ECA_HARMONY_WHEEL" "$STANCOUNTS_SRC" "$STANGENE_SRC" "$REPO[probe,openai]" pytest
  cd "$REPO"
  echo "[container] running acceptance suite ..."
  exec "$V/python" -m pytest tests -q
'
