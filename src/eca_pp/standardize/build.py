"""F7 — build the standard form and write it atomically (spec §4 ⑩, contract I1/I2).

The product holds one matrix (0.6.0): X, the integer counts, as CSR of uint32.
``slim`` runs right after F2 and leaves everything else of the source behind
(layers, obsm, obsp, varm, varp, raw), so F4's gene steps work on the counts
alone; ``finalize`` + ``write_h5ad`` run last. ``lognorm`` is what a reader
applies to X when it needs normalized values (the probe does); it is computed
here directly (scipy), so eca-pp does not depend on scanpy.
"""

from __future__ import annotations

import hashlib
import os

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata.io import write_elem
from anndata.io import write_h5ad as _write_h5ad

from eca_pp.core.atomic_io import atomic_write
from eca_pp.core.layers import layer_names
from eca_pp.core.values import normalize_missing

H5AD_FILENAME = "standardized.h5ad"
FILL = "missing"   # what an empty value of a text obs column becomes (fill_empty)
MERGED_FILENAME = "merged_genes.csv.gz"
TARGET_SUM = 1e4
# uns["eca_pp_standardize"]["X"]: what the product's X holds. Products made before 0.6.0 have no such key: their X is
# lognorm and their counts are in layers["counts"].
X_IS = "counts"
# gzip 4 with the byte shuffle: 1.5 bytes per count on disk against 7.4 uncompressed (2.3 without the shuffle);
# level 9 saves 3% more and writes 7 to 14 times slower.
GZIP = {"compression": "gzip", "compression_opts": 4}


def lognorm(counts, target_sum: float = TARGET_SUM):
    """``log1p(normalize_total(counts, target_sum))`` as float32; sparse in →
    CSR out, dense in → ndarray out. All-zero cells stay all-zero."""
    if sp.issparse(counts):
        X = counts.tocsr().astype(np.float64)
        rs = np.asarray(X.sum(axis=1)).ravel()
        scale = np.divide(target_sum, rs, out=np.zeros_like(rs), where=rs > 0)
        X = sp.diags(scale) @ X
        X.data = np.log1p(X.data)
        return X.astype(np.float32).tocsr()
    C = np.asarray(counts, dtype=np.float64)
    rs = C.sum(axis=1, keepdims=True)
    scale = np.divide(target_sum, rs, out=np.zeros_like(rs), where=rs > 0)
    return np.log1p(C * scale).astype(np.float32)


def as_counts(M):
    """``M`` as a product's X: CSR of uint32, sorted indices, no stored zeros,
    sharing no memory with ``M``. Every value is read (the integer checks
    before F7 look at 200 cells); raises ``ValueError`` when one is not a
    non-negative integer below 2**32."""
    C = sp.csr_matrix(M)
    d = C.data
    if d.dtype.kind == "f":
        r = np.rint(d)
        if not (np.abs(d - r) <= 1e-6).all():  # NaN and inf fail too
            raise ValueError(f"counts are not integers: {int((np.abs(d - r) > 1e-6).sum())} of {d.size} values "
                             f"differ from a whole number by more than 1e-6, or are not finite")
        d = r
    if d.size and (d.min() < 0 or d.max() > np.iinfo(np.uint32).max):
        raise ValueError(f"counts outside 0..2**32-1 (min {d.min():g}, max {d.max():g})")
    C = sp.csr_matrix((d.astype(np.uint32), C.indices.copy(), C.indptr.copy()), shape=C.shape)
    C.eliminate_zeros()
    C.sort_indices()
    return C


def slim(adata, counts):
    """``(product, left)``: a new AnnData with ``counts`` as X (``as_counts``)
    and ``adata``'s obs, var and uns, and the names of what stays behind:
    the other layers, obsm, obsp, varm, varp, and whether there was a raw."""
    left = {"layers": sorted(n for n in layer_names(adata) if adata.layers[n] is not counts),
            **{k: sorted(map(str, getattr(adata, k).keys())) for k in ("obsm", "obsp", "varm", "varp")},
            "raw": adata.raw is not None}
    return ad.AnnData(X=as_counts(counts), obs=adata.obs, var=adata.var, uns=adata.uns), left


def _compared(values: pd.Series) -> pd.Series:
    """A column as ``prune_obs`` compares it: numbers as float64, anything else
    as text with the spellings of "not recorded" as NA."""
    if pd.api.types.is_numeric_dtype(values.dtype):
        return values.astype("float64")
    return normalize_missing(values)


def prune_obs(obs: pd.DataFrame, keep=()) -> dict:
    """Drop, in place, the obs columns that say nothing more: every value
    missing (NaN, blank, "NA", "None": ``normalize_missing``), or the same
    values as an earlier column. A constant column stays, whatever it holds
    ("unknown" is what the authors gave), and two constant columns never count
    as duplicates: they are different fields with one value. ``keep`` columns
    are never dropped and count as the earliest.

    Returns ``{"obs_all_missing": [...], "obs_duplicate": {dropped: kept}}``.
    """
    keep = [c for c in keep if c in obs.columns]
    all_missing, duplicate, seen = [], {}, {}
    for col in [*keep, *(c for c in obs.columns if c not in keep)]:
        v = _compared(obs[col])
        if col not in keep and v.isna().all():
            all_missing.append(col)
            continue
        if v.nunique(dropna=False) <= 1:
            continue
        key = (str(v.dtype), hashlib.sha1(pd.util.hash_pandas_object(v, index=False).to_numpy().tobytes()).digest())
        first = seen.setdefault(key, col)
        if first != col and col not in keep and v.equals(_compared(obs[first])):
            duplicate[col] = first
    for col in (*all_missing, *duplicate):  # in place; DataFrame.drop(inplace=True) is deprecated in pandas 3.1
        del obs[col]
    return {"obs_all_missing": [str(c) for c in all_missing],
            "obs_duplicate": {str(c): str(k) for c, k in duplicate.items()}}


def fill_empty(obs: pd.DataFrame) -> dict:
    """In place: in every text column of obs, the empty values (NaN, "") become
    ``"missing"``, so a cell whose batch or donor was left blank has a value to be
    grouped by whichever column is later named the batch (owner 2026-12-02; before
    0.6.1 a script run after standardize did this on thirteen column names). A text
    column holds strings only, or is a categorical of strings; numbers and booleans
    keep their NaN. Other spellings of "not recorded" ("NA", "None") stay as the
    authors wrote them. Returns ``{column: number of values filled}``.
    """
    filled = {}
    for col in list(obs.columns):
        s = obs[col]
        categorical = isinstance(s.dtype, pd.CategoricalDtype)
        if pd.api.types.infer_dtype(s.cat.categories if categorical else s, skipna=True) != "string":
            continue
        empty = (s.astype("string").fillna("") == "").to_numpy(dtype=bool)
        if not empty.any():
            continue
        if categorical:
            s = s if FILL in s.cat.categories else s.cat.add_categories([FILL])
            obs[col] = s.where(~empty, FILL).cat.remove_unused_categories()
        else:
            obs[col] = s.astype(object).where(~empty, FILL)
        filled[str(col)] = int(empty.sum())
    return filled


def finalize(adata, provenance: dict, keep_obs=()) -> tuple:
    """The last step on a ``slim`` product, in place: prune obs (``prune_obs``),
    fill the empty values of its text columns (``fill_empty``), keep of uns only
    its scalars and text (a source's neighbors, pca or colour entries describe
    what was left behind), and put the provenance in ``uns["eca_pp_standardize"]``
    with what X holds. Returns ``(dropped, filled)``: what was dropped, and how
    many values were filled in which column."""
    dropped = prune_obs(adata.obs, keep_obs)
    filled = fill_empty(adata.obs)
    gone = [k for k, v in adata.uns.items() if not isinstance(v, (str, bytes, bool, int, float, np.generic))]
    for key in gone:
        del adata.uns[key]
    dropped["uns"] = sorted(str(k) for k in gone if not str(k).startswith("eca_pp_"))  # ours are written anew
    adata.uns["eca_pp_standardize"] = {**provenance, "X": X_IS}
    if filled:  # the same record the script left
        adata.uns["eca_pp_standardize"]["obs_empty_filled"] = {"value": FILL, "columns": dict(filled)}
    return dropped, filled


def write_h5ad(adata, outdir: str) -> str:
    """Atomically write ``outdir/standardized.h5ad``, compressed (``GZIP``);
    returns the path. X is written apart from the rest because it alone takes
    the byte shuffle: HDF5 refuses filters on the scalar entries of uns."""
    path = os.path.join(outdir, H5AD_FILENAME)
    with atomic_write(path) as tmp:
        _write_h5ad(tmp, ad.AnnData(obs=adata.obs, var=adata.var, uns=adata.uns), **GZIP)
        with h5py.File(tmp, "a") as f:
            write_elem(f, "X", adata.X, dataset_kwargs={**GZIP, "shuffle": True})
    return path


def write_merged(merged, outdir: str) -> str:
    """Atomically write ``outdir/merged_genes.csv.gz`` (the source features of
    every gene that had several; header only when there is none)."""
    path = os.path.join(outdir, MERGED_FILENAME)
    with atomic_write(path) as tmp:
        merged.to_csv(tmp, index=False, compression="gzip")
    return path
