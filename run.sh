#!/bin/bash
# Sherlock-only environment bootstrap for eca-pp — ALL cluster-specific fixups
# live here, none in the Python code. On any other machine, skip this file and
# `pip install -e .` into a normal environment instead.
#
# Fixups:
#   - unset PYTHONPATH    : drop Lmod's py3.12 numpy/h5py that shadow the venv
#   - eca-ct python       : container-only interpreter (python312-slim.sif, glibc 2.41),
#                           shared with eca-rsi since phase 2 of the containerisation
#                           (eca-pp#5) -- one venv, not a duplicate eca-pp-ct.
#                           stancounts/stangene/eca-pp are editable-installed inside it,
#                           so no STANGENE_SRC shadowing and no hdf5 module are needed.
#                           Set ECA_PP_PYTHON=/path/to/python to override (e.g. a plain
#                           venv on another machine); the old dl2025 native route is
#                           ECA_PP_PYTHON=/scratch/users/chensj16/venvs/dl2025/.venv/bin/python
#                           plus `ml load hdf5/1.14.4` and STANGENE_SRC on PYTHONPATH.
#
# Agent harness note: HARNESS=openai is the default and uses the OpenAI Agents
# SDK with Doubao Turbo and medium reasoning. Set HARNESS=deepseek for the
# source-built dsh CLI at $SCRATCH/tools/deepseek-harness-src/apps/cli/lib/bin.js
# (override with DSH_BIN), or HARNESS=claude for Claude Agent SDK;
# ECA_PP_CLAUDE_CLI may point at an npm-installed Claude CLI on old glibc hosts.
#
# This file runs the code of its own checkout (development, tests). Production is the image of a release
# (owner 2026-12-03): `eca-pp` on PATH (~/.local/bin/eca-pp) runs eca/images/eca-pp-<version>.sif, built by
# container/build-image.sh; `eca-pp CMD ...` takes the same commands as `bash run.sh CMD ...` but test and python.
# ALWAYS run on a compute node, never the login node:
#   bash run.sh run IN.h5ad -o OUT [options of the two steps]   # standardize, then identify-columns
#   bash run.sh standardize SRC.h5ad -o OUTDIR [--min-cells N ...]
#   bash run.sh subset PRODUCT_DIR -o OUTDIR [--obs COL=VALUE ...] [--min-genes N] [--min-counts N]
#   bash run.sh identify-columns STD.h5ad -o OUTDIR [--max-probes N ...]
#   bash run.sh integration-probe STD.h5ad --batch-col COL -o OUTDIR
#   bash run.sh test [pytest args]
#   bash run.sh python script.py
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="${ECA_PP_PYTHON:-/home/groups/lei/chensj16/venvs/eca-pp-ct/python}"

unset PYTHONPATH || true
# The container wrapper forwards PYTHONPATH via APPTAINERENV_PYTHONPATH, so worktree
# overrides still work; $REPO/src keeps a dirty checkout ahead of the editable install.
export PYTHONPATH="$REPO/src"
# Agent SDK initialize handshake: the npm `claude` CLI cold-starts slowly on a
# compute node (node + NFS-backed ~/.claude + plugins), so allow 3 min instead
# of the SDK's 60 s default (value in ms; eca_pp.agent also retries transients).
export CLAUDE_CODE_STREAM_CLOSE_TIMEOUT="${CLAUDE_CODE_STREAM_CLOSE_TIMEOUT:-180000}"

cmd="${1:-}"
shift || true
case "$cmd" in
  run)               exec "$PY" -m eca_pp.run "$@" ;;
  standardize)       exec "$PY" -m eca_pp.standardize "$@" ;;
  subset)            exec "$PY" -m eca_pp.subset "$@" ;;
  identify-columns)  exec "$PY" -m eca_pp.identify_columns "$@" ;;
  integration-probe) exec "$PY" -m eca_pp.probe "$@" ;;
  test)        cd "$REPO"
               exec "$PY" -m pytest -p no:cacheprovider -o addopts="" "$@" ;;
  python)      exec "$PY" "$@" ;;
  *) echo "usage: eca-pp {run|standardize|subset|identify-columns|integration-probe|test|python} [args...]" >&2; exit 64 ;;
esac
