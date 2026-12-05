"""integration-probe — the deterministic small-scale integration trial
(identify-columns spec §5).

A seeded group-preserving subsample → HVG → PCA → Harmony → iLISI.
PCA is computed with brisc, Harmony with eca-harmony (our own, which eca-rsi integrates
with), both on the THREADS CPUs the job was given. The PCA is scanpy's
``scale(max_value=10)`` + ``pca``: the clip is folded into the sparse matrix
first (``_clipped_scaled``), because brisc scales implicitly and cannot clip.
A non-converging or crashing Harmony run is a
LEGITIMATE observation (status ok, ``harmony_converged: false``) — it is
exactly the pathology this tool exists to detect. Heavy dependencies
(scanpy/brisc/eca-harmony/numba/scikit-learn) are imported lazily and ship in the ``[probe]`` extra.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import logging
import os
import sys
import time

import numpy as np
import pandas as pd

from eca_pp.core.colspec import ColumnSpecError, resolve_spec
from eca_pp.core.result import EXIT_ERROR, EXIT_OK, EXIT_REJECTED, new_result, write_result
from eca_pp.standardize.build import lognorm

log = logging.getLogger("eca_pp.probe")

DEFAULT_N_CELLS = 5000
DEFAULT_N_HVG = 2000
N_PCS = 30
SCALE_MAX = 10.0            # sc.pp.scale(max_value=10); the verdict thresholds were set with it
HARMONY_MAX_ITER = 10       # eca-harmony's default, which eca-rsi's cellgraph.harmony runs
HARMONY_RETRY_MAX_ITER = 100  # one more run when the first does not converge (owner 2026-12-05)
# The CPUs the job was given (Slurm's cpuset = the affinity mask), read before brisc and
# eca-harmony are imported (eca-harmony before 0.2.2 widened the mask to every core of the node).
# brisc's PCA, eca-harmony and the LISI use all of them.
THREADS = max(1, len(os.sched_getaffinity(0)))
LISI_PERPLEXITY = 30
MIN_CELLS = 300
MIN_SAMPLED_PER_BATCH = 5


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="eca-pp-integration-probe",
        description="Small-scale integration trial: subsample, run Harmony on "
                    "the given batch column and report its iLISI before and after. "
                    "Diagnoses a batch-column choice; not a production "
                    "integration.")
    p.add_argument("src", help="standardized .h5ad")
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument("--batch-col", required=True, metavar="SPEC",
                   help="obs column name, or a TSV value file (cell_id<TAB>value)")
    p.add_argument("--n-cells", type=int, default=DEFAULT_N_CELLS)
    p.add_argument("--n-hvg", type=int, default=DEFAULT_N_HVG)
    p.add_argument("--seed", type=int, default=0)
    return p


class _Stop(Exception):
    def __init__(self, exit_code: int, reasons: list):
        super().__init__("; ".join(reasons))
        self.exit_code = exit_code
        self.reasons = reasons


def x_form(X) -> tuple[str | None, str | None]:
    """What a product's X holds: ``("counts", None)`` (the standard form since
    0.6.0, contract I1) or ``("log1p", None)`` (log1p(normalize_total(counts)),
    the form before), else ``(None, why it is neither)``. Whole numbers decide
    first: a matrix of small counts also passes the log1p test."""
    from stancounts import detect_normalization

    if X is None:
        return None, "X is missing; run eca-pp-standardize or eca-pp-subset first"
    d = detect_normalization(X)
    if d["is_integer"]:
        return "counts", None
    if d["is_log1p"]:
        return "log1p", None
    return None, (f"X holds values that are neither counts nor log1p-normalised (max {d['max_value']:.4g}); "
                  f"run eca-pp-standardize or eca-pp-subset first")


def _group_stats(values: pd.Series) -> dict:
    sizes = values.value_counts(dropna=True)
    if not len(sizes):
        return {"n_batches": 0, "min_cells": 0,
                "median_cells": 0.0, "max_cells": 0}
    return {"n_batches": int(len(sizes)), "min_cells": int(sizes.min()),
            "median_cells": float(sizes.median()), "max_cells": int(sizes.max())}


def _stratified_indices(batch: pd.Series, n_keep: int, seed: int) -> np.ndarray:
    """Seeded sample that preserves every batch group when the budget allows.

    Reserve up to ``MIN_SAMPLED_PER_BATCH`` cells per group, then fill the
    remaining budget uniformly from all unselected cells.  This prevents a
    valid rare barcode-derived batch from disappearing by chance while still
    keeping the bulk of the sample representative of the full dataset.
    """
    n = len(batch)
    if n_keep >= n:
        return np.arange(n)
    rng = np.random.default_rng(seed)
    groups = []
    arr = batch.astype("string").to_numpy()
    for value in sorted(pd.unique(arr), key=str):
        groups.append(np.flatnonzero(arr == value))
    reserve = min(MIN_SAMPLED_PER_BATCH, n_keep // len(groups))
    selected = []
    if reserve:
        for idx in groups:
            selected.extend(rng.choice(idx, min(reserve, len(idx)),
                                       replace=False).tolist())
    selected_arr = np.asarray(selected, dtype=int)
    left = n_keep - len(selected_arr)
    if left:
        available = np.setdiff1d(np.arange(n), selected_arr, assume_unique=False)
        selected_arr = np.concatenate(
            [selected_arr, rng.choice(available, left, replace=False)])
    return np.sort(selected_arr)


def _lisi_median(embedding: np.ndarray, labels: pd.Series) -> float:
    from eca_pp.probe.lisi import lisi

    perp = min(LISI_PERPLEXITY, max(5, embedding.shape[0] // 4))
    return float(np.median(lisi(embedding, labels.to_numpy(), perp, THREADS)))


def _norm_ilisi(v: float, n: int) -> float:
    return round((v - 1) / (n - 1), 4) if n > 1 else 0.0


def _pc_regression_r2(pcs: np.ndarray, var_ratio: np.ndarray, batch: pd.Series) -> float:
    """Variance-ratio-weighted one-way ANOVA R^2 of batch on each PC."""
    codes = pd.Categorical(batch.to_numpy()).codes
    r2 = []
    for i in range(pcs.shape[1]):
        x = pcs[:, i]
        gm = x.mean()
        ss_tot = ((x - gm) ** 2).sum()
        if ss_tot <= 0:
            r2.append(0.0)
            continue
        df = pd.DataFrame({"x": x, "g": codes}).groupby("g")["x"]
        ss_between = (df.count() * (df.mean() - gm) ** 2).sum()
        r2.append(float(ss_between / ss_tot))
    w = var_ratio[: pcs.shape[1]]
    return round(float((np.asarray(r2) * w).sum() / w.sum()), 4)


def _brisc(n_obs: int, X=None, var=None, obs=None, obsm=None):
    """A brisc dataset from arrays, built as eca-rsi's cellgraph builds it."""
    import polars as pl
    import scipy.sparse as sp
    from brisc import SingleCell

    X = (sp.csr_array((n_obs, 1), dtype=np.float32) if X is None
         else sp.csr_array(X, dtype=np.float32))
    var = pl.DataFrame({"_gene": np.arange(X.shape[1]).astype(str), **(var or {})})
    obs = pl.DataFrame({"_cell": np.arange(n_obs).astype(str), **(obs or {})})
    return SingleCell(X=X, obs=obs, var=var, obsm=obsm or {},
                      num_threads=THREADS).skip_qc()


def _clipped_scaled(X, max_value: float = SCALE_MAX):
    """Sparse ``Xh`` with X's pattern such that ``Xh + 1 c^T`` equals
    ``clip(scale(X), -max_value, max_value)``, scale() being scanpy's: zero mean, unit
    variance (ddof=1), a zero variance left alone.

    ``c`` holds the value every zero entry of a gene takes after scaling and clipping:
    one constant per column, which a centred PCA removes. So the centred, unscaled PCA
    of ``Xh`` is the PCA of the clipped scaled matrix, and nothing is densified."""
    import scipy.sparse as sp

    X = sp.csr_matrix(X, dtype=np.float64)
    n = X.shape[0]
    mean = np.asarray(X.mean(axis=0)).ravel()
    var = (np.asarray(X.multiply(X).mean(axis=0)).ravel() - mean ** 2) * n / (n - 1)
    std = np.sqrt(np.maximum(var, 0))
    std[std == 0] = 1
    zero = np.clip(-mean / std, -max_value, max_value)
    z = np.clip((X.data - mean[X.indices]) / std[X.indices], -max_value, max_value)
    return sp.csr_matrix(((z - zero[X.indices]).astype(np.float32), X.indices, X.indptr),
                         shape=X.shape)


def _pca(X, n_comps: int, seed: int) -> np.ndarray:
    """PCs of the log-normalized cells x genes matrix ``X`` (its highly variable genes):
    each gene scaled to unit variance and clipped at SCALE_MAX, then brisc's IRLBA with
    centring only. float32, cells x n_comps; the same for any number of threads."""
    s = _brisc(X.shape[0], X=_clipped_scaled(X)).with_uns(normalized=True)
    try:
        # match_parallel: one thread computes what several do
        s = s.pca(QC_column=None, hvg_column=None, num_PCs=int(n_comps), seed=seed,
                  scale=False, match_parallel=THREADS == 1)
    except TypeError as exc:
        if "scale" not in str(exc):
            raise
        raise _Stop(EXIT_ERROR, ["this brisc has no pca(scale=False): it needs a release after "
                                 "0.2.6, or a build of upstream main from f7b9812 on"]) from exc
    return np.ascontiguousarray(s.obsm["pca"], dtype=np.float32)


def _run_harmony(pcs: np.ndarray, batch: pd.Series, seed: int):
    """(embedding, converged, note, iterations) — crash/non-convergence is an observation.

    eca-harmony's Harmony2 at its defaults (converged: the objective changes by less
    than 0.01, relatively, within HARMONY_MAX_ITER iterations) on THREADS threads. A run
    that does not converge is repeated once with HARMONY_RETRY_MAX_ITER iterations (owner
    2026-12-05; baietal SCP259 and SCP1884 converge in 11 and 14); the same seed repeats
    the first run's iterations. `iterations` holds harmony_iterations and
    harmony_max_iterations of the last run, kept when the embedding is unusable
    (harmony_iterations null when that run raised).
    A seed and a thread count give one embedding; another thread count gives a
    slightly different one."""
    iterations = {}
    try:
        from eca_harmony import eharmonize

        x, labels = np.ascontiguousarray(pcs, dtype=np.float32), batch.to_numpy().astype(str)
        for cap in (HARMONY_MAX_ITER, HARMONY_RETRY_MAX_ITER):
            iterations = {"harmony_iterations": None, "harmony_max_iterations": cap}
            post, info = eharmonize(x, labels, seed=seed, max_iterations=cap,
                                    num_threads=THREADS, return_info=True)
            iterations["harmony_iterations"] = int(info["iterations"])
            if info["converged"]:
                break
        post = np.ascontiguousarray(post, dtype=np.float32)
        if post.shape != pcs.shape or not np.isfinite(post).all():
            raise ValueError(f"unusable embedding, shape {post.shape}")
        converged = bool(info["converged"])
        note = "" if converged else (f"harmony did not converge in {HARMONY_MAX_ITER} "
                                     f"iterations, nor in {cap} on the retry")
        return post, converged, note, iterations
    except Exception as exc:  # noqa: BLE001 - the crash IS the signal
        return None, False, f"harmony raised {type(exc).__name__}: {exc}", iterations


def _run(args, res: dict, adata=None) -> int:
    import anndata as ad
    import scanpy as sc

    timings = res["metrics"].setdefault("timings", {})
    t0 = time.perf_counter()

    if adata is None:
        adata = ad.read_h5ad(args.src)
    form, problem = x_form(adata.X)
    if problem:
        raise _Stop(EXIT_REJECTED, [problem])
    if adata.n_obs < MIN_CELLS:
        raise _Stop(EXIT_REJECTED, [f"only {adata.n_obs} cells (< {MIN_CELLS}) "
                                    f"— too small to probe"])
    try:
        batch_full, _ = resolve_spec(adata, args.batch_col)
    except ColumnSpecError as exc:
        raise _Stop(EXIT_REJECTED, [str(exc)])
    full_stats = _group_stats(batch_full)
    batch_missing = batch_full.isna()
    full_stats["n_batch_missing"] = int(batch_missing.sum())
    full_stats["batch_missing_frac"] = round(float(batch_missing.mean()), 4)
    res["metrics"].update(full_stats)
    if full_stats["n_batches"] < 2:
        raise _Stop(EXIT_REJECTED, [f"batch column {args.batch_col!r} has a "
                                    f"single group — nothing to correct"])
    if batch_missing.any():
        adata = adata[~batch_missing.to_numpy()].copy()
        batch_full = batch_full.loc[~batch_missing]
        res["reasons"].append(
            f"excluded {int(batch_missing.sum())} cells with missing batch labels from the probe")
    if adata.n_obs < MIN_CELLS:
        raise _Stop(EXIT_REJECTED, [
            f"only {adata.n_obs} cells have known batch labels (< {MIN_CELLS})"])
    timings["load"] = round(time.perf_counter() - t0, 3); t0 = time.perf_counter()

    # One seeded, group-preserving subsample for this candidate.
    n_keep = min(args.n_cells, adata.n_obs)
    idx = _stratified_indices(batch_full, n_keep, args.seed)
    # Counts in X (0.6 form): the genes the source does not have are not data, and the
    # normalization runs here, on the sampled cells (a cell's values depend on no other cell).
    measured = (adata.var["in_source"].to_numpy(dtype=bool)
                if form == "counts" and "in_source" in adata.var.columns else slice(None))
    A = adata[idx, measured].copy()
    if form == "counts":
        A.X = lognorm(A.X)
    batch = batch_full.iloc[idx]
    n_b = int(batch.nunique())
    res["metrics"]["n_cells_sampled"] = n_keep
    res["metrics"]["n_batches_sampled"] = n_b
    res["metrics"]["sampling"] = "stratified_min_per_batch"
    if n_b < 2:
        raise _Stop(EXIT_REJECTED, ["subsample retained a single batch — "
                                    "raise --n-cells"])

    sc.pp.highly_variable_genes(A, n_top_genes=min(args.n_hvg, A.n_vars - 1))
    hvg = A.var.highly_variable.to_numpy()
    n_comps = min(N_PCS, A.n_obs - 1, int(hvg.sum()) - 1)
    pre = _pca(A.X[:, hvg], n_comps, args.seed)
    timings["hvg_pca"] = round(time.perf_counter() - t0, 3); t0 = time.perf_counter()

    post, converged, note, iterations = _run_harmony(pre, batch, args.seed)
    timings["harmony"] = round(time.perf_counter() - t0, 3); t0 = time.perf_counter()

    m = res["metrics"]
    m["harmony_converged"] = converged
    m.update(iterations)
    if note:
        res["reasons"].append(note)
    m["pc_regression_r2"] = _pc_regression_r2(pre, pre.var(axis=0), batch)
    m["engine"] = (f"brisc {importlib.metadata.version('brisc')} (PCA), "
                   f"eca-harmony {importlib.metadata.version('eca-harmony')} (Harmony)")
    m["threads"] = THREADS
    ilisi_pre = _lisi_median(pre, batch)
    m.update({"ilisi_pre": round(ilisi_pre, 3),
              "ilisi_norm_pre": _norm_ilisi(ilisi_pre, n_b),
              "ilisi_post": None, "ilisi_norm_post": None})
    if post is not None:
        ilisi_post = _lisi_median(post, batch)
        m.update({"ilisi_post": round(ilisi_post, 3),
                  "ilisi_norm_post": _norm_ilisi(ilisi_post, n_b)})
    timings["lisi"] = round(time.perf_counter() - t0, 3)

    res["status"] = "ok"
    return EXIT_OK


def main(argv=None, adata=None) -> int:
    """``adata``: the dataset at ``src`` when the caller already holds it in memory
    (identify-columns, once per candidate); it is read from, never modified."""
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO, stream=sys.stderr,
                        format="%(levelname)s %(name)s: %(message)s")
    params = {"batch_col": args.batch_col,
              "n_cells": args.n_cells, "n_hvg": args.n_hvg, "seed": args.seed}
    res = new_result("integration_probe", os.path.abspath(args.src), params)

    t0 = time.perf_counter()
    try:
        from eca_pp.core.run_outputs import archive_outputs

        archive_outputs(args.outdir, "integration_probe", args.src)
        code = _run(args, res, adata)
    except _Stop as stop:
        res["status"] = "rejected"
        res["rejected_at"] = "input"
        res["reasons"].extend(stop.reasons)
        code = stop.exit_code
        log.warning("rejected: %s", "; ".join(stop.reasons))
    except Exception as exc:  # noqa: BLE001
        log.exception("unexpected error")
        res["status"] = "error"
        res["reasons"].append(f"{type(exc).__name__}: {exc}")
        code = EXIT_ERROR
    res["metrics"].setdefault("timings", {})["total"] = \
        round(time.perf_counter() - t0, 3)
    res["exit_code"] = code
    try:
        write_result(args.outdir, res)
    except Exception:  # noqa: BLE001
        log.exception("failed to write result.json")
        if code == EXIT_OK:
            code = EXIT_ERROR
    return code


def cli() -> None:
    raise SystemExit(main())


if __name__ == "__main__":
    cli()
