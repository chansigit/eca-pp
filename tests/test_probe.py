"""integration-probe tests (identify-columns spec §10)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

from eca_pp.probe.cli import _stratified_indices, main
from intdata import make_integration_h5ad

RNG = np.random.default_rng(7)


def run(tmp_path, src, *extra):
    out = tmp_path / "probe"
    code = main([str(src), "-o", str(out), *map(str, extra)])
    res = json.loads((out / "result.json").read_text())
    assert res["exit_code"] == code
    return code, res


def test_true_batch_column_shows_effect_and_gain(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    code, res = run(tmp_path, src, "--batch-col", "batch", "--n-cells", 600)
    assert code == 0 and res["status"] == "ok"
    m = res["metrics"]
    assert m["n_batches"] == 2
    assert not [k for k in m if "clisi" in k]   # 0.5.8: the verdict reads iLISI only
    assert m["ilisi_norm_pre"] < 0.6          # real batch effect separates
    assert m["harmony_converged"] is True
    assert m["engine"].startswith("brisc ") and "eca-harmony " in m["engine"]
    assert m["threads"] >= 1
    assert m["ilisi_norm_post"] - m["ilisi_norm_pre"] >= 0.1
    assert "umap" not in res


def test_lisi_matches_harmonypy():
    """0.6.4 computes LISI itself (numba + scikit-learn); the values must stay harmonypy 2.0's, which set the
    verdict thresholds -- also with more coincident cells (of one label) than the perplexity. Coincident cells of
    several labels can differ: harmonypy's kd-tree breaks distance ties in its own order (probe/lisi.py)."""
    hp = pytest.importorskip("harmonypy")
    from eca_pp.probe.lisi import lisi

    rng = np.random.default_rng(3)
    X = rng.normal(size=(600, 10)) + np.repeat(np.arange(3), 200)[:, None]
    X[:40] = X[0]
    lab = np.repeat(["a", "b"], 300)
    ref = hp.compute_lisi(X, pd.DataFrame({"l": lab}), ["l"], 30)[:, 0]
    assert np.abs(lisi(X, lab, 30, 2) - ref).max() < 1e-9


def test_shuffled_labels_show_no_effect(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0, obs_extra={
        "shuffled": RNG.permutation(np.repeat(["b0", "b1"], 300))})
    code, res = run(tmp_path, src, "--batch-col", "shuffled", "--n-cells", 600)
    assert code == 0
    m = res["metrics"]
    assert m["ilisi_norm_pre"] > 0.8          # random labels are pre-mixed
    assert m["pc_regression_r2"] < 0.05


def test_no_effect_data_reports_premixed(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=1.0)
    code, res = run(tmp_path, src, "--batch-col", "batch", "--n-cells", 600)
    assert code == 0
    m = res["metrics"]
    assert m["ilisi_norm_pre"] > 0.8
    assert m["pc_regression_r2"] < 0.05


def test_pathological_micro_batches_recorded_not_crashed(tmp_path):
    n = 600
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=1.0, obs_extra={
        "micro": np.array([f"g{i % 150}" for i in range(n)])})
    code, res = run(tmp_path, src, "--batch-col", "micro", "--n-cells", 600)
    assert code == 0 and res["status"] == "ok"
    assert isinstance(res["metrics"]["harmony_converged"], bool)


def test_single_batch_rejected(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", obs_extra={
        "mono": np.repeat("only", 600)})
    code, res = run(tmp_path, src, "--batch-col", "mono")
    assert code == 2 and res["status"] == "rejected"


def test_clipped_scaled_is_scanpy_scale_up_to_column_constants():
    import scanpy as sc
    import scipy.sparse as sp

    from eca_pp.probe.cli import _clipped_scaled

    # ~8 expressing cells in 2000 per gene: their z-scores are near 16, so the clip acts
    X = sp.random(2000, 40, density=0.004, format="csr", random_state=3, dtype=np.float64)
    X.data = np.log1p(20 * X.data)
    ref = sc.pp.scale(X.toarray(), max_value=10, copy=True)
    got = _clipped_scaled(X).toarray().astype(np.float64)
    assert np.abs(ref).max() == 10                    # the clip is exercised
    np.testing.assert_allclose(got - got.mean(0), ref - ref.mean(0), atol=1e-5)


def test_missing_column_rejected(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad")
    code, res = run(tmp_path, src, "--batch-col", "nope")
    assert code == 2 and any("nope" in r for r in res["reasons"])


def test_tsv_spec(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    import anndata as ad
    A = ad.read_h5ad(src)
    tsv = tmp_path / "batch.tsv"
    lines = ["cell_id\tvalue"] + [f"{c}\t{b}" for c, b in
                                  zip(A.obs_names, A.obs["batch"])]
    tsv.write_text("\n".join(lines) + "\n")
    code, res = run(tmp_path, src, "--batch-col", tsv, "--n-cells", 600)
    assert code == 0
    assert res["metrics"]["n_batches"] == 2


def test_reproducible(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    _, r1 = run(tmp_path / "a", src, "--batch-col", "batch", "--n-cells", 500)
    _, r2 = run(tmp_path / "b", src, "--batch-col", "batch", "--n-cells", 500)
    assert r1["metrics"]["ilisi_norm_pre"] == r2["metrics"]["ilisi_norm_pre"]
    assert r1["metrics"]["ilisi_norm_post"] == r2["metrics"]["ilisi_norm_post"]


def test_in_memory_dataset_gives_the_file_result(tmp_path):
    import anndata as ad
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    argv = [str(src), "--batch-col", "batch", "--n-cells", "600"]
    a = ad.read_h5ad(src)
    obs, shape = a.obs.copy(), a.shape
    assert main([*argv, "-o", str(tmp_path / "file")]) == 0
    assert main([*argv, "-o", str(tmp_path / "mem")], adata=a) == 0
    file, mem = (json.loads((tmp_path / d / "result.json").read_text())["metrics"] for d in ("file", "mem"))
    assert file.pop("timings")["load"] > mem.pop("timings")["load"]
    assert file == mem
    assert a.shape == shape and a.obs.equals(obs)      # the caller's dataset is untouched


def test_counts_in_x_give_the_result_of_the_log1p_form(tmp_path):
    """The 0.6 form (counts in X) is normalized by the probe itself, and the genes the
    source does not have (all-zero columns of the species' list) change nothing."""
    import anndata as ad
    import scipy.sparse as sp
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    old = ad.read_h5ad(src)
    C = old.layers["counts"].astype(np.uint32)
    new = ad.AnnData(X=C, obs=old.obs, var=old.var[[]])
    padded = ad.AnnData(X=sp.hstack([C, sp.csr_matrix((C.shape[0], 50), dtype=np.uint32)]).tocsr(), obs=old.obs)
    padded.var["in_source"] = [True] * C.shape[1] + [False] * 50
    got = {}
    for name, a in (("old", old), ("new", new), ("padded", padded)):
        assert main([str(src), "--batch-col", "batch", "--n-cells", "600", "-o", str(tmp_path / name)], adata=a) == 0
        got[name] = json.loads((tmp_path / name / "result.json").read_text())["metrics"]
        got[name].pop("timings")
    assert got["new"] == got["padded"]
    for key in ("ilisi_norm_pre", "ilisi_norm_post", "pc_regression_r2"):
        assert abs(got["new"][key] - got["old"][key]) <= 0.002


def test_stratified_sample_preserves_rare_batch_and_is_reproducible():
    import pandas as pd
    batch = pd.Series(["common"] * 999 + ["rare"])
    first = _stratified_indices(batch, 100, seed=3)
    second = _stratified_indices(batch, 100, seed=3)
    assert np.array_equal(first, second)
    assert 999 in first


def test_probe_excludes_missing_batch_labels(tmp_path):
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    import anndata as ad
    A = ad.read_h5ad(src)
    A.obs["batch_missing"] = A.obs["batch"].astype(object)
    A.obs.loc[A.obs.index[:30], "batch_missing"] = ""
    A.write_h5ad(src)
    code, res = run(tmp_path, src, "--batch-col", "batch_missing", "--n-cells", 500)
    assert code == 0
    assert res["metrics"]["n_batch_missing"] == 30
    assert res["metrics"]["n_batches_sampled"] == 2
    assert res["metrics"]["sampling"] == "stratified_min_per_batch"


def test_harmony_retries_with_100_iterations(monkeypatch):
    # owner 2026-12-05: a run that does not converge in 10 iterations runs once more with 100; the metrics
    # name the iterations and the cap of the last run.
    import eca_harmony

    from eca_pp.probe import cli as P

    caps = []

    def converges_at_14(x, labels, *, max_iterations, **kw):
        caps.append(max_iterations)
        return x.copy(), {"converged": max_iterations >= 14, "iterations": min(max_iterations, 14)}

    pcs = np.random.default_rng(0).normal(size=(40, 5)).astype(np.float32)
    batch = pd.Series(["a", "b"] * 20)
    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at_14)
    _, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert caps == [10, 100] and converged and note == ""
    assert it == {"harmony_iterations": 14, "harmony_max_iterations": 100}
    caps.clear()
    monkeypatch.setattr(eca_harmony, "eharmonize",
                        lambda x, labels, *, max_iterations, **kw: (x.copy(), {"converged": False,
                                                                              "iterations": max_iterations}))
    _, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert not converged and "nor in 100 on the retry" in note and it["harmony_max_iterations"] == 100
    # a first run that converges is the only one; the retry's embedding is the one returned
    caps.clear()

    def converges_at(n):
        def f(x, labels, *, max_iterations, **kw):
            caps.append(max_iterations)
            return x + max_iterations, {"converged": max_iterations >= n, "iterations": min(max_iterations, n)}
        return f

    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at(4))
    post, converged, _, it = P._run_harmony(pcs, batch, 0)
    assert caps == [10] and converged and it == {"harmony_iterations": 4, "harmony_max_iterations": 10}
    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at(14))
    post, *_ = P._run_harmony(pcs, batch, 0)
    assert np.allclose(post, pcs + 100)
    # an unusable embedding is a failed run that keeps its iterations
    monkeypatch.setattr(eca_harmony, "eharmonize",
                        lambda x, labels, *, max_iterations, **kw: (x * np.inf, {"converged": True,
                                                                                "iterations": 4}))
    post, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert post is None and not converged and "unusable embedding" in note
    assert it == {"harmony_iterations": 4, "harmony_max_iterations": 10}
    # a retry that raises: its cap, no iterations

    def raises_on_retry(x, labels, *, max_iterations, **kw):
        if max_iterations == 100:
            raise RuntimeError("boom")
        return x.copy(), {"converged": False, "iterations": 10}

    monkeypatch.setattr(eca_harmony, "eharmonize", raises_on_retry)
    post, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert post is None and not converged and note == "harmony raised RuntimeError: boom"
    assert it == {"harmony_iterations": None, "harmony_max_iterations": 100}
