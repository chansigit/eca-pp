"""standardize v0.2 — validate, gate, locate counts, resolve species, harmonize
genes, compute QC, write the standard form.

Flow (spec §4):

    ①  F1       no load: file exists → is_hdf5 → has obs/var structure
    ②  F3-pre   no load: n_cells peeked from HDF5 metadata (millisecond fast-reject)
    ③  load     anndata.read_h5ad
    ③b F1b      prefer .raw when it holds MORE genes than X (scanpy HVG subsets):
                rebuild on raw's gene space, drop the HVG-space layers
    ④  F3-pre   provisional genes gate on X's nonzero structure (skipped when
                untrustworthy: scaled X, missing X)
    ⑤  F2       counts location & recovery (countsloc: stancounts + 3-layer defence)
    ⑥  F3-final authoritative re-check of both gates on the true counts
    ⑦  F4a      species resolution ladder (T0 --species → T1 infer → T2 --llm → T3 block)
                (an unknown --species code is rejected up front, before any load)
    ⑥b F7a      slim: from here on the object is the counts (X, CSR of uint32),
                obs, var and uns; the source's other matrices are left behind
    ⑧  F4       harmonize gene names; drop unmappable features (default); sum the
                features of one gene and lay the genes on the species' fixed list;
                re-gate
    ⑨  F5       authoritative QC obs columns on the final gene space
    ⑩  F7       build (prune obs and uns, provenance) → atomic, compressed
                standardized.h5ad
    ⑪          atomically write result.json; exit per spec §7

Produces ``OUTDIR/standardized.h5ad`` + ``OUTDIR/merged_genes.csv.gz`` +
``OUTDIR/result.json``. The product holds one matrix, the counts in X (0.6.0).
report.md / qc.png and metacols (F6/F8) join later; the CLI signature only grows.
"""

from __future__ import annotations

import argparse
import logging
import os
import sys
import time

import anndata as ad
import h5py

from eca_pp import __version__
from eca_pp.core.layers import has_layers
from eca_pp.standardize import build, countsloc, harmonize, rawspace
from eca_pp.standardize import species as species_ladder
from eca_pp.standardize.qc import QC_COLS, apply_qc, count_n_genes_detected, has_negative
from eca_pp.core.result import (
    EXIT_BLOCKED,
    EXIT_ERROR,
    EXIT_OK,
    EXIT_REJECTED,
    new_result,
    write_result,
)

log = logging.getLogger("eca_pp.standardize")


class _Stop(Exception):
    """Terminal non-ok outcome; carries everything result.json needs."""

    def __init__(self, exit_code: int, status: str, rejected_at: str | None, reasons):
        super().__init__("; ".join(reasons))
        self.exit_code = exit_code
        self.status = status
        self.rejected_at = rejected_at
        self.reasons = list(reasons)


class _Timer:
    """Per-stage wall-time laps, recorded live into result.json's
    ``metrics.timings`` — partial timings survive any early stop."""

    def __init__(self, sink: dict):
        self._t = time.perf_counter()
        self.laps = sink

    def lap(self, label: str) -> None:
        now = time.perf_counter()
        self.laps[label] = round(now - self._t, 3)
        self._t = now


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="eca-pp-standardize",
        description="Standardize one single-cell h5ad sample: validate, hard-gate "
                    "QC, locate counts, resolve species, harmonize gene names, "
                    "compute QC; writes OUTDIR/standardized.h5ad + result.json.")
    p.add_argument("src", help="source .h5ad")
    p.add_argument("-o", "--outdir", required=True, help="output directory")
    add_options(p)
    return p


def add_options(p) -> None:
    """The options of this step; ``eca-pp run`` offers the same ones."""
    p.add_argument("--min-cells", type=int, default=100,
                   help="reject samples below this many cells (default 100)")
    p.add_argument("--min-genes", type=int, default=5000,
                   help="reject samples below this many detected genes (default 5000)")
    p.add_argument("--counts-layer", default=None, metavar="NAME",
                   help="use this layer as counts (skips inference)")
    p.add_argument("--no-ncell-ngene-gate", dest="no_gate", action="store_true",
                   help="disable the two hard QC gates, --min-cells and --min-genes "
                        "(metrics still recorded); --no-gate before 0.6.1")
    p.add_argument("--species", default=None, metavar="CODE",
                   help="species (skips inference): hs=human, mm=mouse, rn=rat, "
                        "dr=zebrafish, dm=fruit_fly, ce=c_elegans, "
                        "cyno=cynomolgus, rhesus, marmoset, lemur=mouse_lemur; "
                        "full names accepted too")
    p.add_argument("--llm", action="store_true",
                   help="allow one LLM call as a species-inference fallback "
                        "(off by default; uses the selected HARNESS backend)")
    p.add_argument("--keep-unmapped", action="store_true",
                   help="keep unmappable features under their original names "
                        "instead of dropping them (default: drop)")
    p.add_argument("--no-raw-expand", action="store_true",
                   help="do not switch to .raw's gene space when raw carries more "
                        "genes than X (default: switch; raw is trusted)")


def _peek_n_obs(f: h5py.File) -> int | None:
    """n_obs from HDF5 structure without loading any matrix; None if undeterminable."""
    x = f.get("X")
    if isinstance(x, h5py.Dataset):
        return int(x.shape[0])
    if isinstance(x, h5py.Group):
        shape = x.attrs.get("shape")
        if shape is not None:
            return int(shape[0])
    obs = f.get("obs")
    if isinstance(obs, h5py.Group):
        idx = obs.attrs.get("_index")
        if isinstance(idx, bytes):
            idx = idx.decode()
        if isinstance(idx, str):
            ds = obs.get(idx)
            if isinstance(ds, h5py.Dataset):
                return int(ds.shape[0])
    return None


def _pre_gate_matrix(adata, counts_layer: str | None):
    """(matrix, trusted, exact) for the provisional genes gate.

    A designated counts layer is exact. Otherwise defer to counts discovery
    whenever another layer or raw exists: X may have been independently
    filtered or transformed and cannot reject those alternate sources.
    """
    if counts_layer and counts_layer in adata.layers:
        return adata.layers[counts_layer], True, True
    # NOTE: never test ``len(adata.layers)`` here — anndata >= 0.13 lists X as
    # ``layers[None]`` so the length is always >= 1 and this gate would never
    # fire (see eca_pp.core.layers).
    if counts_layer or has_layers(adata) or adata.raw is not None:
        return None, False, False
    X = adata.X
    if X is None or has_negative(X):
        return None, False, False
    return X, True, False


def _run(args, res: dict) -> int:
    src = res["src"]
    gates = not args.no_gate
    timer = _Timer(res["metrics"].setdefault("timings", {}))

    # ⓪ Driver parameters that can be checked without touching the data. An
    # unknown --species code used to surface only at F4a, after the full load
    # and counts recovery — a costly way to learn about a typo.
    if args.species:
        try:
            species_ladder.validate_cli_species(args.species)
        except ValueError as exc:
            raise _Stop(EXIT_BLOCKED, "needs_review", None, [str(exc)])

    # ① F1 — input validation, nothing loaded.
    if not os.path.isfile(src):
        raise _Stop(EXIT_REJECTED, "rejected", "input", [f"no such file: {src}"])
    if not h5py.is_hdf5(src):
        raise _Stop(EXIT_REJECTED, "rejected", "input",
                    [f"not an HDF5 file (signature check failed): {src}"])
    with h5py.File(src, "r") as f:
        if "obs" not in f or "var" not in f:
            raise _Stop(EXIT_REJECTED, "rejected", "input",
                        ["HDF5 but not an h5ad: missing obs/var groups"])
        n_obs = _peek_n_obs(f)

    # ② F3-pre — cells gate from metadata (fast reject before any load).
    if n_obs is not None:
        res["metrics"]["n_cells"] = n_obs
        if gates and n_obs < args.min_cells:
            raise _Stop(EXIT_REJECTED, "rejected", "pre_gate",
                        [f"n_cells {n_obs} < min_cells {args.min_cells}"])
    timer.lap("f1_validate")

    # ③ load.
    log.info("loading %s", src)
    adata = ad.read_h5ad(src)
    res["metrics"]["n_cells"] = int(adata.n_obs)
    res["metrics"]["n_vars"] = int(adata.n_vars)
    if gates and adata.n_obs < args.min_cells:  # authoritative (peek may have missed)
        raise _Stop(EXIT_REJECTED, "rejected", "pre_gate",
                    [f"n_cells {adata.n_obs} < min_cells {args.min_cells}"])

    # ③b F1b — the full transcriptome may live only in .raw.
    adata, expansion = rawspace.maybe_expand(adata, enabled=not args.no_raw_expand)
    res["metrics"]["raw_expansion"] = expansion.as_dict()
    if expansion.applied:
        res["metrics"]["n_vars"] = int(adata.n_vars)
        log.info("raw expansion: %s (dropped HVG-space layers %s)",
                 expansion.reason, expansion.dropped_layers)

    # ④ F3-pre — provisional genes gate.
    pm, trusted, exact = _pre_gate_matrix(adata, args.counts_layer)
    if gates and trusted:
        nd = count_n_genes_detected(pm)
        res["metrics"]["n_genes_detected"] = nd
        if nd < args.min_genes:
            note = "" if exact else " (assessed on X's nonzero structure)"
            raise _Stop(EXIT_REJECTED, "rejected", "pre_gate",
                        [f"n_genes_detected {nd} < min_genes {args.min_genes}{note}"])
    timer.lap("load")

    # ⑤ F2 — counts location & recovery.
    log.info("locating counts ...")
    loc = countsloc.resolve(adata, counts_layer=args.counts_layer)
    res["layers"] = loc.census
    res["metrics"]["x_normalization"] = loc.x_normalization
    if loc.outcome == "blocked":
        raise _Stop(EXIT_BLOCKED, "needs_review", None, loc.blocked)
    if loc.outcome == "unavailable":
        raise _Stop(EXIT_REJECTED, "rejected", "counts_recovery", loc.blocked)
    res["metrics"].update({
        "counts_source": loc.source,
        "counts_integer": loc.counts_integer,
        "counts_name_recognized": loc.name_recognized,
        "counts_adopted_by": loc.adopted_by,
    })
    log.info("counts: %s (via %s)", loc.source, loc.adopted_by)
    timer.lap("f2_counts")

    # ⑥ F3-final — authoritative gates on the true counts.
    n_cells = int(loc.counts.shape[0])
    nd = count_n_genes_detected(loc.counts)
    res["metrics"]["n_cells"] = n_cells
    res["metrics"]["n_genes_detected"] = nd
    if gates:
        reasons = []
        if n_cells < args.min_cells:
            reasons.append(f"n_cells {n_cells} < min_cells {args.min_cells}")
        if nd < args.min_genes:
            reasons.append(f"n_genes_detected {nd} < min_genes {args.min_genes}")
        if reasons:
            raise _Stop(EXIT_REJECTED, "rejected", "final_gate", reasons)
    # Review notes accumulate directly in result.json's ``reasons`` so that a
    # later _Stop (species blocked, final gate after gene dropping, ...) still
    # reports everything found so far — they used to live in a local list that
    # only the success path copied over.
    review = res["reasons"]
    review.extend(loc.needs_review)

    if loc.ignored_layers:
        res["metrics"]["ignored_counts_layers"] = list(loc.ignored_layers)
    timer.lap("f3_gates")

    # F7's first half, NOW: the counts become X and the source's other matrices
    # are left behind, so F4 and F5 work on the counts alone. This is also the
    # first time every value is read: the integer checks so far are sampled.
    try:
        adata, dropped = build.slim(adata, loc.counts)
    except ValueError as exc:
        raise _Stop(EXIT_BLOCKED, "needs_review", None,
                    [f"counts from {loc.source!r}: {exc} — decide with --counts-layer"])
    res["metrics"]["dropped"] = dropped
    timer.lap("f7a_slim")

    # ⑦ F4a — species resolution ladder.
    try:
        spec = species_ladder.resolve(adata, cli_species=args.species, llm=args.llm)
    except ValueError as exc:  # unknown --species code: a driver mistake, decide again
        raise _Stop(EXIT_BLOCKED, "needs_review", None, [str(exc)])
    res["species"] = spec.as_dict()
    if spec.resolved is None:
        hint = ("LLM fallback also failed — " if args.llm else "") + \
               "decide and re-run with --species CODE"
        raise _Stop(EXIT_BLOCKED, "needs_review", None,
                    [f"species could not be resolved deterministically; {hint} "
                     f"(evidence in result.json species.evidence)"])
    log.info("species: %s (%s, confidence %.2f)",
             spec.resolved, spec.source, spec.confidence)
    timer.lap("f4a_species")

    # ⑧ F4 — harmonize gene names; drop unmappable features (default); re-gate.
    adata, hstats, hreasons = harmonize.harmonize_genes(
        adata, spec.resolved, keep_unmapped=args.keep_unmapped)
    adata, gstats, merged = harmonize.to_gene_space(adata, spec.resolved)
    hstats.update(gstats)
    res["metrics"]["harmonization"] = hstats
    res["metrics"]["n_vars"] = int(adata.n_vars)
    review.extend(hreasons)
    nd = count_n_genes_detected(adata.X)
    res["metrics"]["n_genes_detected"] = nd
    if gates and nd < args.min_genes:
        raise _Stop(EXIT_REJECTED, "rejected", "final_gate",
                    [f"n_genes_detected {nd} < min_genes {args.min_genes} "
                     f"after dropping unmappable features"])
    log.info("harmonized: %d features kept, %d dropped; %d genes in the source (%d of them from "
             "%d features), on the gene space of %d", hstats["genes_kept"],
             sum(hstats["genes_dropped"].values()), hstats["genes_in_source"], hstats["genes_merged"],
             hstats["features_merged"], hstats["gene_space"]["gene_space_n"])
    timer.lap("f4_harmonize")

    # ⑨ F5 — authoritative QC obs columns on the final gene space. Zero mt/hb
    # matches are NORMAL (pre-filtered matrices, species without RBC hemoglobin)
    # — recorded in metrics.qc, logged, but never flagged for review.
    qstats = apply_qc(adata, spec.resolved)
    res["metrics"]["qc"] = qstats
    if qstats["n_mt_genes"] == 0:
        log.info("0 mitochondrial genes matched — pct_counts_mt is all zeros")
    if qstats["n_hb_genes"] == 0:
        log.info("0 hemoglobin genes matched — pct_counts_hb is all zeros")
    timer.lap("f5_qc")

    # ⑩ F7 — build the standard form and write it atomically.
    gone, filled = build.finalize(adata, {
        "step_version": __version__,
        "species": spec.resolved,
        "species_code": spec.code or "",
        "species_source": spec.source or "",
        "counts_source": loc.source,
        "counts_adopted_by": loc.adopted_by,
        "ignored_counts_layers": ",".join(loc.ignored_layers),
        "raw_expanded": "true" if expansion.applied else "false",
        **hstats["gene_space"],
    }, keep_obs=QC_COLS)
    dropped.update(gone)
    res["metrics"]["obs_empty_filled"] = {"value": build.FILL, "columns": filled}
    if filled:
        log.info("obs: empty values of %d text columns are now %r", len(filled), build.FILL)
    if dropped["obs_all_missing"] or dropped["obs_duplicate"]:
        log.info("obs: dropped %d all-missing and %d duplicate columns",
                 len(dropped["obs_all_missing"]), len(dropped["obs_duplicate"]))
    build.write_merged(merged, args.outdir)
    res["output"] = build.write_h5ad(adata, args.outdir)
    timer.lap("f7_build_write")
    log.info("wrote %s", res["output"])

    res["status"] = "needs_review" if review else "ok"
    return EXIT_OK


def main(argv=None) -> int:
    return run(build_parser().parse_args(argv))


def run(args) -> int:
    """The step on parsed options (``eca-pp run`` calls this with its own)."""
    logging.basicConfig(level=logging.INFO, stream=sys.stderr,
                        format="%(levelname)s %(name)s: %(message)s")
    params = {"min_cells": args.min_cells, "min_genes": args.min_genes,
              "counts_layer": args.counts_layer, "no_gate": args.no_gate,
              "species": args.species, "llm": args.llm,
              "keep_unmapped": args.keep_unmapped,
              "no_raw_expand": args.no_raw_expand}
    res = new_result("standardize", os.path.abspath(args.src), params)

    t0 = time.perf_counter()
    try:
        from eca_pp.core.run_outputs import archive_outputs

        archive_outputs(args.outdir, "standardize", args.src)
        code = _run(args, res)
    except _Stop as stop:
        res["status"] = stop.status
        res["rejected_at"] = stop.rejected_at
        # The stop reason leads; review notes gathered before the stop follow.
        res["reasons"] = list(stop.reasons) + res["reasons"]
        code = stop.exit_code
        log.warning("%s: %s", stop.status, "; ".join(stop.reasons))
    except Exception as exc:  # noqa: BLE001 - anything else is exit 1
        log.exception("unexpected error")
        res["status"] = "error"
        res["reasons"].append(f"{type(exc).__name__}: {exc}")
        code = EXIT_ERROR

    res["metrics"].setdefault("timings", {})["total"] = \
        round(time.perf_counter() - t0, 3)
    res["exit_code"] = code
    try:
        path = write_result(args.outdir, res)
        log.info("wrote %s (status=%s, exit=%d)", path, res["status"], code)
    except Exception:  # noqa: BLE001 - a success we can't record is not a success
        log.exception("failed to write result.json")
        if code == EXIT_OK:
            code = EXIT_ERROR
    return code


def cli() -> None:
    raise SystemExit(main())


if __name__ == "__main__":
    cli()
