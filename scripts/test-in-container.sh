#!/bin/bash
# Portability proof: inside a stock python:3.12-slim container (no dl2025 venv, no
# Lmod modules, no cluster fixups), build a venv from LOCAL SOURCE ONLY — stancounts
# + eca-pp via `pip install <dir>` — and run the same acceptance suite run.sh runs
# natively. Third-party deps (numpy/scipy/h5py/anndata) come from PyPI wheels, and
# eca-pca and eca-harmony from releases of our repositories (see below), eca-neighbors from PyPI.
#
#   bash scripts/test-in-container.sh [image.sif]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SIF="${1:-${ECA_SIF:-/home/groups/lei/chensj16/eca/images/base/python312-slim.sif}}"
STANCOUNTS_SRC="${STANCOUNTS_SRC:-/home/groups/lei/chensj16/eca/src/stancounts}"
STANGENE_SRC="${STANGENE_SRC:-/home/groups/lei/chensj16/eca/src/stangene}"
PIP_CACHE="${PIP_CACHE:-$SCRATCH/pip-cache}"
# eca-pca, the probe's PCA (0.6.11; see pyproject.toml): the wheel of its release v0.1.3, with the sha256 pip checks.
# ECA_PCA_WHEEL=<file> installs a local copy of the same wheel instead.
ECA_PCA_WHEEL="${ECA_PCA_WHEEL:-https://github.com/chansigit/eca-pca/releases/download/v0.1.3/eca_pca-0.1.3-cp311-abi3-manylinux_2_34_x86_64.whl#sha256=dcbdc3a404f1b7989086c6c9437065ad516f301c8bc389c648d1ca5a71ef9c74}"
BIND=/scratch,/home/users
# eca-harmony, the probe's Harmony (0.6.4): the cp312 wheel of its release v0.2.5 (0.6.13); ECA_HARMONY_WHEEL=<file> likewise.
ECA_HARMONY_WHEEL="${ECA_HARMONY_WHEEL:-https://github.com/chansigit/eca-harmony/releases/download/v0.2.5/eca_harmony-0.2.5-cp312-cp312-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl#sha256=52f321ed97c4413a3d7c654f3bfd243c08c0794cb31fcfa66b91f6be1245ce08}"
if [ -f "$ECA_PCA_WHEEL" ]; then BIND="$BIND,$(dirname "$ECA_PCA_WHEEL")"; fi
if [ -f "$ECA_HARMONY_WHEEL" ]; then BIND="$BIND,$(dirname "$ECA_HARMONY_WHEEL")"; fi

# --cleanenv: no host env leaks in (PYTHONPATH etc.) — the point is purity.
exec apptainer exec --cleanenv \
    -B "$BIND" \
    --env REPO="$REPO",STANCOUNTS_SRC="$STANCOUNTS_SRC",STANGENE_SRC="$STANGENE_SRC",PIP_CACHE="$PIP_CACHE",ECA_PCA_WHEEL="$ECA_PCA_WHEEL",ECA_HARMONY_WHEEL="$ECA_HARMONY_WHEEL" \
    "$SIF" bash -c '
  set -euo pipefail
  echo "[container] $(python --version) @ $(cat /etc/os-release | grep PRETTY | cut -d= -f2)"
  python -m venv --clear "$REPO/.ctr-venv"
  V="$REPO/.ctr-venv/bin"
  echo "[container] pip install from local sources, eca-pca from $ECA_PCA_WHEEL, eca-harmony from $ECA_HARMONY_WHEEL ..."
  "$V/pip" install -q --cache-dir "$PIP_CACHE" \
      "$ECA_PCA_WHEEL" "$ECA_HARMONY_WHEEL" "$STANCOUNTS_SRC" "$STANGENE_SRC" "$REPO[probe,openai]" pytest
  cd "$REPO"
  echo "[container] running acceptance suite ..."
  exec "$V/python" -m pytest tests -q
'
