"""eca-pp run: standardize, then identify-columns, in one command (0.6.1)."""

from __future__ import annotations

import json

import pytest
import scipy.sparse as sp
from dsets import make_counts, write_h5ad

import eca_pp.run as run_cmd
from eca_pp.core.result import EXIT_OK, EXIT_REJECTED
from eca_pp.identify_columns import cli as identify_columns
from eca_pp.identify_columns.policies import PolicyUnavailable


def _no_model(monkeypatch):
    class Unavailable(identify_columns.AgentClassifier):
        def __init__(self, *args, **kwargs):
            raise PolicyUnavailable("no model in the tests")
    monkeypatch.setattr(identify_columns, "AgentClassifier", Unavailable)


def test_run_does_both_steps_into_one_folder(tmp_path, monkeypatch):
    _no_model(monkeypatch)
    src = write_h5ad(tmp_path / "s.h5ad", sp.csr_matrix(make_counts()))
    out = tmp_path / "out"
    # one option of each step: both reach their step
    assert run_cmd.main([str(src), "-o", str(out), "--species", "hs", "--no-probe"]) == EXIT_OK
    std = json.loads((out / "standardize" / "result.json").read_text())
    idc = json.loads((out / "identify_columns" / "result.json").read_text())
    product = out / "standardize" / "standardized.h5ad"
    assert product.is_file() and std["params"]["species"] == "hs"
    assert idc["src"] == str(product) and idc["params"]["no_probe"] is True


def test_run_ends_where_standardize_stops(tmp_path):
    src = write_h5ad(tmp_path / "s.h5ad", sp.csr_matrix(make_counts(n=20)))   # under --min-cells
    out = tmp_path / "out"
    assert run_cmd.main([str(src), "-o", str(out)]) == EXIT_REJECTED
    assert (out / "standardize" / "result.json").is_file() and not (out / "identify_columns").exists()


def test_run_takes_absolute_paths_only(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for argv in (["s.h5ad", "-o", str(tmp_path / "out")], [str(tmp_path / "s.h5ad"), "-o", "out"]):
        with pytest.raises(SystemExit) as stop:
            run_cmd.main(argv)
        assert stop.value.code == 2
    assert not (tmp_path / "out").exists()
