#!/bin/bash
# Portability proof: inside a stock python:3.12-slim container (no dl2025 venv, no
# Lmod modules, no cluster fixups), build a venv from LOCAL SOURCE ONLY — stancounts
# + eca-pp via `pip install <dir>` — and run the same acceptance suite run.sh runs
# natively. Third-party deps (numpy/scipy/h5py/anndata) come from PyPI wheels.
#
#   bash scripts/test-in-container.sh [image.sif]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SIF="${1:-${ECA_SIF:-/home/groups/lei/chensj16/eca/images/base/python312-slim.sif}}"
STANCOUNTS_SRC="${STANCOUNTS_SRC:-/home/groups/lei/chensj16/eca/src/stancounts}"
STANGENE_SRC="${STANGENE_SRC:-/home/groups/lei/chensj16/eca/src/stangene}"
PIP_CACHE="${PIP_CACHE:-$SCRATCH/pip-cache}"
# our build of brisc main at f7b9812 (pca(scale=False) is in no PyPI release yet; see pyproject.toml)
BRISC_WHEEL="${BRISC_WHEEL:-/home/groups/lei/chensj16/venvs/brisc-eval/wheels/brisc-0.2.7.dev6+gf7b9812-cp312-cp312-manylinux_2_39_x86_64.whl}"

# --cleanenv: no host env leaks in (PYTHONPATH etc.) — the point is purity.
exec apptainer exec --cleanenv \
    -B /scratch,/home/users,"$(dirname "$BRISC_WHEEL")" \
    --env REPO="$REPO",STANCOUNTS_SRC="$STANCOUNTS_SRC",STANGENE_SRC="$STANGENE_SRC",PIP_CACHE="$PIP_CACHE",BRISC_WHEEL="$BRISC_WHEEL" \
    "$SIF" bash -c '
  set -euo pipefail
  echo "[container] $(python --version) @ $(cat /etc/os-release | grep PRETTY | cut -d= -f2)"
  python -m venv --clear "$REPO/.ctr-venv"
  V="$REPO/.ctr-venv/bin"
  echo "[container] pip install from local sources ..."
  "$V/pip" install -q --cache-dir "$PIP_CACHE" \
      "$BRISC_WHEEL" "$STANCOUNTS_SRC" "$STANGENE_SRC" "$REPO[probe,agent]" pytest
  cd "$REPO"
  echo "[container] running acceptance suite ..."
  exec "$V/python" -m pytest tests -q
'
