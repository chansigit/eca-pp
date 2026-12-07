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
    assert m["engine"].startswith("eca-pca ") and "eca-harmony " in m["engine"] and "eca-neighbors " in m["engine"]
    assert m["threads"] >= 1
    assert m["ilisi_norm_post"] - m["ilisi_norm_pre"] >= 0.1
    assert "umap" not in res


def test_lisi_matches_harmonypy():
    """0.6.4 computes LISI itself (numba + eca-neighbors since 0.6.13, scikit-learn before); the values must stay harmonypy 2.0's, which set the
    verdict thresholds -- also with more coincident cells (of one label) than the perplexity. Coincident cells of
    several labels can differ: harmonypy's kd-tree breaks distance ties in its own order (probe/lisi.py)."""
    hp = pytest.importorskip("harmonypy")
    from eca_pp.probe.lisi import lisi

    rng = np.random.default_rng(3)
    # float32 values, as the probe's embeddings (eca-neighbors searches float32 since 0.6.13)
    X = (rng.normal(size=(600, 10)) + np.repeat(np.arange(3), 200)[:, None]).astype(np.float32).astype(np.float64)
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


def test_pca_is_scanpy_scale_and_pca():
    """The probe's PCA (eca-pca since 0.6.11) is scanpy's scale(max_value=10) + pca, with which the
    verdict thresholds were set: the same PCs up to sign, the clip exercised."""
    import scanpy as sc
    import scipy.sparse as sp

    from eca_pp.probe.cli import _pca

    rng = np.random.default_rng(3)
    X = sp.random(2000, 300, density=0.05, format="csr", random_state=3, dtype=np.float64)
    X.data = np.log1p(20 * X.data)
    X[:2, :5] = 8.0                                   # two high cells: z-scores near 30, so the clip acts
    X = sp.csr_matrix(X)
    hvg = np.zeros(300, bool); hvg[rng.choice(300, 200, replace=False)] = True; hvg[:5] = True
    ref = sc.pp.scale(X[:, hvg].toarray(), max_value=10, copy=True)
    assert np.abs(ref).max() == 10
    ref = sc.tl.pca(ref, n_comps=10, svd_solver="arpack", random_state=0)
    got = _pca(X, hvg, 10)
    assert got.dtype == np.float32 and got.shape == (2000, 10)
    r = [abs(np.corrcoef(got[:, k], ref[:, k])[0, 1]) for k in range(10)]
    assert min(r) > 0.9999, r


def test_in_memory_dataset_gives_the_file_result(tmp_path):
    import anndata as ad
    src = make_integration_h5ad(tmp_path / "s.h5ad", effect=4.0)
    argv = [str(src), "--batch-col", "batch", "--n-cells", "600"]
    a = ad.read_h5ad(src)
    obs, shape = a.obs.copy(), a.shape
    assert main([*argv, "-o", str(tmp_path / "file")]) == 0
    assert main([*argv, "-o", str(tmp_path / "mem")], adata=a) == 0
    file, mem = (json.loads((tmp_path / d / "result.json").read_text())["metrics"] for d in ("file", "mem"))
    file.pop("timings"), mem.pop("timings")  # no timing check: 0.1 s apart, it flipped under node load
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


def test_harmony_runs_at_most_100_iterations(monkeypatch):
    # owner 2026-12-05 (0.6.7): one run, capped at 100 (eca-harmony stops when it converges); the metrics
    # name the iterations and the cap, also when the embedding is unusable or Harmony raises.
    import eca_harmony

    from eca_pp.probe import cli as P

    caps = []

    def converges_at(n, post=lambda x: x.copy()):
        def f(x, labels, *, max_iterations, **kw):
            caps.append(max_iterations)
            return post(x), {"converged": max_iterations >= n, "iterations": min(max_iterations, n)}
        return f

    pcs = np.random.default_rng(0).normal(size=(40, 5)).astype(np.float32)
    batch = pd.Series(["a", "b"] * 20)
    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at(14))
    _, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert caps == [100] and converged and note == ""
    assert it == {"harmony_iterations": 14, "harmony_max_iterations": 100}
    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at(10_000))
    _, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert not converged and note == "harmony did not converge in 100 iterations"
    assert it == {"harmony_iterations": 100, "harmony_max_iterations": 100}
    monkeypatch.setattr(eca_harmony, "eharmonize", converges_at(4, lambda x: x * np.inf))
    post, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert post is None and not converged and "unusable embedding" in note
    assert it == {"harmony_iterations": 4, "harmony_max_iterations": 100}

    def raises(x, labels, **kw):
        raise RuntimeError("boom")

    monkeypatch.setattr(eca_harmony, "eharmonize", raises)
    post, converged, note, it = P._run_harmony(pcs, batch, 0)
    assert post is None and not converged and note == "harmony raised RuntimeError: boom"
    assert it == {"harmony_iterations": None, "harmony_max_iterations": 100}
