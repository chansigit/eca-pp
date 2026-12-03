"""subset tests (subset spec): the subset keeps the standard form (I1-I4), says why each
dropped cell went, re-checks the source's gates, and a file whose X holds neither counts
nor log1p values is rejected by the probe and by identify-columns before any model call."""

from __future__ import annotations

import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from dsets import lognorm, make_counts, run_cli, write_h5ad
from intdata import make_integration_h5ad

from eca_pp.core.layers import layer_names
from eca_pp.core.result import EXIT_OK, EXIT_REJECTED
from eca_pp.core.run_outputs import archive_outputs
from eca_pp.subset.cli import main


def product(tmp_path, n=600, **obs):
    """A standardize product (its OUTDIR) of n synthetic cells with the given obs columns."""
    c = make_counts(n=n)
    src = write_h5ad(tmp_path / "s.h5ad", lognorm(c), {"counts": sp.csr_matrix(c)}, obs=obs)
    code, _ = run_cli(tmp_path, src)
    assert code == EXIT_OK
    return tmp_path / "out"


def subset(tmp_path, src, *extra, name="sub"):
    out = tmp_path / name
    code = main([str(src), "-o", str(out), *map(str, extra)])
    res = json.loads((out / "result.json").read_text())
    assert res["exit_code"] == code
    return code, res, out


def test_subset_keeps_the_standard_form_and_says_why_each_cell_went(tmp_path):
    method = np.array(["10X", "smartseq"] * 300)
    src = product(tmp_path, method=method)
    full = ad.read_h5ad(src / "standardized.h5ad")
    C = full.X
    genes, total = np.diff(C.indptr), np.asarray(C.sum(axis=1)).ravel()
    # thresholds equal to real cells' values: those cells must go (strictly greater keeps)
    g_cell, c_cell = np.argsort(genes)[60], np.argsort(total)[60]
    min_genes, min_counts = int(genes[g_cell]), float(total[c_cell])
    code, res, out = subset(tmp_path, src, "--obs", "method=10X", "--min-genes", min_genes,
                            "--min-counts", min_counts)
    assert code == EXIT_OK and res["step"] == "subset"
    keep = (method == "10X") & (genes > min_genes) & (total > min_counts)
    sub = ad.read_h5ad(out / "standardized.h5ad")
    assert list(sub.obs_names) == list(full.obs_names[keep])
    # I1: one matrix, X: the source's counts of the kept cells
    assert sp.isspmatrix_csr(sub.X) and sub.X.dtype == np.uint32 and not layer_names(sub)
    L = sub.X.toarray()
    np.testing.assert_array_equal(L, C[keep].toarray())
    assert list(sub.var_names) == list(full.var_names)
    # I4: QC recomputed, the source's values not backed up as __original
    np.testing.assert_allclose(sub.obs["total_counts"], L.sum(axis=1))
    assert not any(c.endswith("__original") for c in sub.obs.columns)
    assert sub.uns["eca_pp_standardize"] == full.uns["eca_pp_standardize"] and "eca_pp_subset" in sub.uns
    d = res["derived_from"]
    assert d["n_source_cells"] == 600 and d["n_dropped"] == int((~keep).sum()) and len(d["src_sha256"]) == 64
    assert res["metrics"]["n_cells"] == int(keep.sum())
    dropped = pd.read_csv(out / "dropped_cells.csv.gz", dtype=str).set_index("cell_id").reason
    assert set(dropped.index) == set(full.obs_names[~keep])
    names = list(full.obs_names)
    assert f"n_genes<={min_genes}" in dropped[names[g_cell]].split("+")
    assert f"n_counts<={min_counts:g}" in dropped[names[c_cell]].split("+")
    smart = names[1]
    assert dropped[smart].split("+")[0] == "obs method!=10X"


def test_only_the_counts_reach_the_subset(tmp_path):
    src = product(tmp_path, donor=np.array(["d1", "d2"] * 300), note=np.array(["", "seen"] * 300))
    path = src / "standardized.h5ad"
    A = ad.read_h5ad(path)   # what somebody added to the product's file since
    A.obsm["X_umap"] = np.zeros((A.n_obs, 2))
    A.varm["loadings"] = np.zeros((A.n_vars, 2))
    A.obsp["connectivities"] = sp.identity(A.n_obs, format="csr")
    A.layers["scale_data"] = A.X.astype(np.float32)
    A.write_h5ad(path)
    code, res, out = subset(tmp_path, src, "--obs", "donor=d1")
    sub = ad.read_h5ad(out / "standardized.h5ad")
    assert code == EXIT_OK and not (len(sub.obsm) or len(sub.varm) or len(sub.obsp) or layer_names(sub))
    assert (sub.X != A.X[::2]).nnz == 0
    d = res["metrics"]["dropped"]
    assert (d["layers"], d["obsm"], d["varm"], d["obsp"]) == (
        ["scale_data"], ["X_umap"], ["loadings"], ["connectivities"])
    assert d["obs_all_missing"] == ["note"] and d["uns"] == []   # no value left in the kept cells
    code, _, out = subset(tmp_path, src, "--obs", "donor=d1", "--counts-only", name="lean")  # no effect since 0.6.0
    lean = ad.read_h5ad(out / "standardized.h5ad")
    assert code == EXIT_OK and (lean.X != sub.X).nnz == 0
    pd.testing.assert_frame_equal(lean.obs, sub.obs)


def test_a_source_in_the_form_before_0_6_is_rejected(tmp_path):
    src = product(tmp_path, n=300)
    path = src / "standardized.h5ad"
    A = ad.read_h5ad(path)
    A.layers["counts"] = A.X.copy()
    A.X = lognorm(A.X.toarray())
    del A.uns["eca_pp_standardize"]["X"]
    A.write_h5ad(path)
    code, res, out = subset(tmp_path, src)
    assert code == EXIT_REJECTED and res["rejected_at"] == "input" and "0.6 form" in res["reasons"][0]
    assert not (out / "standardized.h5ad").exists()


def test_a_subset_below_the_source_gates_is_rejected(tmp_path):
    src = product(tmp_path, n=300, method=np.array(["rare"] * 50 + ["10X"] * 250))
    code, res, out = subset(tmp_path, src, "--obs", "method=rare")
    assert code == EXIT_REJECTED and res["rejected_at"] == "final_gate"
    assert "n_cells 50 < min_cells 100" in res["reasons"]
    assert not (out / "standardized.h5ad").exists()


def test_a_source_that_is_not_ready_is_rejected(tmp_path):
    src = product(tmp_path, n=300)
    rj = src / "result.json"
    rj.write_text(json.dumps({**json.loads(rj.read_text()), "status": "rejected"}))
    code, res, _ = subset(tmp_path, src)
    assert code == EXIT_REJECTED and res["rejected_at"] == "input"


def test_rerun_archives_the_previous_subset(tmp_path):
    out = tmp_path / "o"
    out.mkdir()
    for name in ("result.json", "standardized.h5ad", "dropped_cells.csv.gz"):
        (out / name).write_text(name)
    archive_outputs(str(out), "subset", str(tmp_path / "in.h5ad"))
    assert len(list((out / ".history").glob("*/dropped_cells.csv.gz"))) == 1


class _NoModel:
    def classify(self, state):
        raise AssertionError("the model must not be called on a product whose X the probes cannot use")


def test_x_that_is_neither_counts_nor_log1p_is_rejected_by_probe_and_identify_columns(tmp_path):
    from eca_pp.identify_columns.cli import main as identify
    from eca_pp.probe.cli import main as probe

    src = make_integration_h5ad(tmp_path / "ok.h5ad")
    A = ad.read_h5ad(src)
    A.X = A.X * 1.7  # rescaled: no longer log1p(normalize_total(counts)), and not counts
    bad = tmp_path / "bad.h5ad"
    A.write_h5ad(bad)
    code = probe([str(bad), "-o", str(tmp_path / "p"), "--batch-col", "batch"])
    res = json.loads((tmp_path / "p" / "result.json").read_text())
    assert code == EXIT_REJECTED and "neither counts nor log1p" in res["reasons"][0]
    code = identify([str(bad), "-o", str(tmp_path / "i")], classifier=_NoModel())
    res = json.loads((tmp_path / "i" / "result.json").read_text())
    assert code == EXIT_REJECTED and res["status"] == "rejected" and "neither counts nor log1p" in res["reasons"][0]
