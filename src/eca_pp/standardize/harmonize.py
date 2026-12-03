"""F4 — gene-name harmonization: rename to canonical symbols, drop unmappable
features by default (spec §5.3).

stangene's five-tier cascade annotates every feature; ``harmonize_genes``
applies the policy: the original names and the full mapping provenance go into
``var``, and features with ``mapping_status`` in ``DROP_STATUSES`` are removed
from the matrix — unless ``keep_unmapped`` is set, in which
case they stay under their original names. An unmappable fraction above
``DROP_FRAC_REVIEW`` flags ``needs_review`` (usually a wrong species or a
non-gene feature table), unless most of the unmappable names are an
annotation's placeholders (``placeholder_name``, 0.6.1).

``to_gene_space`` then gives the product its gene axis (0.6.0, spec §5.3b): the
features of one gene are summed, and the genes are laid on the species' fixed
list (``gene_space``: every record of stangene's reference, in a fixed order),
with all-zero columns for the genes the source does not have.
"""

from __future__ import annotations

import functools
import hashlib
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import stangene
from stangene.species import get_species_config
from anndata.utils import make_index_unique

from eca_pp.core.columns import preserve_column

MAPPING_COLS = [
    "gene_id_harmonized", "gene_symbol_harmonized", "mapping_status",
    "mapping_confidence", "mapping_source", "mapping_notes",
]
DROP_STATUSES = ("unmapped", "ambiguous", "non_gene_feature")
DROP_FRAC_REVIEW = 0.30
# What an annotation calls a gene that has no official symbol, or a name it holds twice: a clone-based name
# (RP11-34P13.7, AC013461.1), a name with a duplicate suffix (CCDC7.1 as R writes it, MIR222HG-1 as anndata does),
# the bare Ensembl ID of a gene of this species. The species' gene list has no place for these, so a source full of
# them is an old or unnamed annotation, not a wrong species call. An Ensembl ID of another species is no placeholder:
# ENSMUSG... in a human run is the wrong species call the review exists to catch. Owner 2026-12-02/03: over half of the
# unmappable names; on the 41 inputs on Oak that still lose over 30% with stangene 0.6.0 they are 92-100% of the loss.
def placeholder_name(species: str) -> re.Pattern:
    prefix = re.escape(get_species_config(species).ensembl_prefix)
    # the suffix rule leaves Ensembl IDs alone, or the version of another species' ID (ENSMUSG...3) would count
    return re.compile(rf"^(?!ENS[A-Z]*G\d).*[.-]\d{{1,2}}$|^{prefix}\d+(\.\d+)?$")


MERGED_COLS = ["gene_id", "gene", "original_feature_name", "mapping_status",
               "n_cells", "total_counts", "n_cells_2plus"]


def _canonical_name(symbol, status, original: str) -> str:
    """Canonical symbol, or the original name when unmappable/blank."""
    if status in DROP_STATUSES:
        return original
    if symbol is None or (isinstance(symbol, float) and pd.isna(symbol)):
        return original
    s = str(symbol).strip()
    return s if s else original


def harmonize_genes(adata, species: str, *, keep_unmapped: bool = False):
    """Harmonize ``adata``'s features for ``species``.

    Returns ``(adata_out, stats, review_reasons)``. ``adata_out`` is a new
    object when features were dropped, else the mutated input. ``stats`` matches the result.json ``harmonization``
    block; ``review_reasons`` is non-empty when the driver should look.
    """
    harmon = stangene.harmonize_anndata(adata, species)
    mt = harmon.mapping_table
    if len(mt) != adata.n_vars:
        raise ValueError(
            f"harmonization rows ({len(mt)}) != adata.n_vars ({adata.n_vars})")

    # Provenance first (row-aligned), so it travels through the subset below.
    preserve_column(adata.var, "original_feature_name")
    adata.var["original_feature_name"] = list(adata.var_names)
    for col in MAPPING_COLS:
        if col in mt.columns:
            vals = pd.Series(list(mt[col]), index=adata.var.index)
            if vals.dtype == object:
                # stangene leaves None/NaN in text columns (e.g. mapping_notes);
                # h5py cannot write a mixed None/str column, so blank them.
                vals = vals.where(vals.notna(), "").map(str)
            preserve_column(adata.var, col)
            adata.var[col] = vals

    status = np.array(
        [s if isinstance(s, str) and s else "unmapped"
         for s in mt["mapping_status"]], dtype=object)
    n = len(status)
    unmappable = {s: int((status == s).sum()) for s in DROP_STATUSES}
    n_unmappable = sum(unmappable.values())
    frac = (n_unmappable / n) if n else 0.0
    placeholder = placeholder_name(species)
    n_placeholder = sum(bool(placeholder.search(str(name)))
                        for name in adata.var_names[np.isin(status, DROP_STATUSES)])

    if keep_unmapped or n_unmappable == 0:
        out = adata
        dropped = {s: 0 for s in DROP_STATUSES}
        n_dropped = 0
    else:
        keep = ~np.isin(status, DROP_STATUSES)
        out = adata[:, keep].copy()
        dropped, n_dropped = unmappable, n_unmappable

    # Keys carry the unit (genes, never cells) so result.json is unambiguous.
    stats = {
        "genes_kept": int(out.n_vars),
        "genes_dropped": dropped,
        "genes_dropped_frac": round((n_dropped / n) if n else 0.0, 4),
        "genes_unmappable": unmappable,
        "genes_unmappable_placeholder_named": int(n_placeholder),
        "keep_unmapped": bool(keep_unmapped),
    }
    reasons = []
    if frac > DROP_FRAC_REVIEW and 2 * n_placeholder <= n_unmappable:   # owner 2026-12-02: placeholders are no cause to look
        fate = "kept by --keep-unmapped" if keep_unmapped else "dropped"
        reasons.append(
            f"{frac:.0%} of features are unmappable for species {species!r} "
            f"({fate}) — check the species call and the feature table")

    new_names = [
        _canonical_name(sym, st, orig)
        for sym, st, orig in zip(out.var["gene_symbol_harmonized"],
                                 out.var["mapping_status"],
                                 out.var["original_feature_name"])
    ]
    out.var_names = pd.Index(new_names, dtype=object)
    out.var_names_make_unique()
    return out, stats, reasons


@functools.lru_cache(maxsize=None)
def gene_space(species: str):
    """The species' fixed gene list: every record of stangene's reference, one
    row per harmonized gene id, sorted by id.

    Returns ``(table, stamp)``. ``table`` is indexed by gene id, with ``name``
    (the symbol, made unique: the product's ``var_names``); do not modify it,
    it is cached. ``stamp`` identifies the list: two products with the same
    ``gene_space_sha256`` have the same genes under the same names in the same
    order.
    """
    ref = stangene.load_reference(species)
    gt = ref["gene_table"]
    # as stangene: the Ensembl id, or the source's own id (HGNC:, MGI:) without one
    gid = gt["ensembl_id"].where(gt["ensembl_id"].notna() & (gt["ensembl_id"] != ""), gt["source_id"])
    t = pd.DataFrame({"gene_id": gid.to_numpy(), "symbol": gt["symbol"].to_numpy()}).dropna(subset=["gene_id"])
    # An id carried by two records (3 in human) resolves to the later one, as in stangene's lookup.
    t = t.drop_duplicates("gene_id", keep="last").sort_values("gene_id")
    sym = t["symbol"].fillna("").astype(str).str.strip()
    t["symbol"] = sym.where(sym != "", t["gene_id"].astype(str)).to_numpy()
    t["name"] = make_index_unique(pd.Index(t["symbol"].to_numpy(), dtype=object)).to_numpy()
    if not t["name"].is_unique:
        raise ValueError(f"gene space of {species}: names are not unique")
    lines = "\n".join(f"{i}\t{n}" for i, n in zip(t["gene_id"], t["name"]))
    stamp = {
        "gene_space_species": species,
        "gene_space_n": int(len(t)),
        "gene_space_sha256": hashlib.sha256(lines.encode()).hexdigest(),
        "gene_space_reference": str(ref.get("metadata", {}).get("download_timestamp", "")),
        "gene_space_stangene": stangene.__version__,
    }
    return t.set_index("gene_id")[["name"]], stamp


def to_gene_space(adata, species: str):
    """Sum the features of one gene and lay ``adata`` on the species' gene space.

    ``adata`` comes from ``harmonize_genes`` and holds the counts in X (CSR of
    uint32: ``build.slim``). One sparse product does all of it: the columns of
    the features that share a ``gene_id_harmonized`` are added, the genes take
    the order of ``gene_space(species)``, and a gene without a source feature
    is an all-zero column, which costs no stored value (``var["in_source"]``
    False: not measured, which is not a measured zero). Kept features with no
    place in the list (``--keep-unmapped``) follow it, in their order.

    Returns ``(adata_out, stats, merged)``: ``stats`` joins the result.json
    ``harmonization`` block, and ``merged`` has one row per source feature of
    every gene that had several (``MERGED_COLS``), with the cells each has
    counts in and the cells where two of them do.
    """
    space, stamp = gene_space(species)
    n, n_space = adata.n_vars, len(space)
    gid = (adata.var["gene_id_harmonized"].astype(str).to_numpy()
           if "gene_id_harmonized" in adata.var.columns else np.full(n, "", dtype=object))
    pos = space.index.get_indexer(gid)
    extra = np.flatnonzero(pos < 0)
    pos[extra] = n_space + np.arange(len(extra))
    n_out = n_space + len(extra)
    per_gene = np.bincount(pos, minlength=n_out)
    in_multi = per_gene[pos] > 1

    counts = adata.X
    M = sp.csr_matrix((np.ones(n, dtype=counts.dtype), (np.arange(n), pos)), shape=(n, n_out))
    X = (counts @ M).tocsr()
    X.sort_indices()
    # A uint32 sum wraps around silently, and each wrap lowers the total by 2**32: equal totals mean no count was lost.
    if int(X.data.sum(dtype=np.uint64)) != int(counts.data.sum(dtype=np.uint64)):
        raise ValueError("summing the features of one gene changed the total count (a sum above 2**32-1?)")

    # var: the row of each gene's first source feature; the text columns of this step joined over all of them.
    order = np.argsort(pos, kind="stable")
    first = order[np.r_[True, np.diff(pos[order]) > 0]] if n else order
    var = adata.var.iloc[first].set_axis(pos[first]).reindex(np.arange(n_out))
    # The harmonized symbol is the gene's name in var_names; as a column it would hold the same text a second
    # time, 1.3 MB of a human product and 3.1 MB of a mouse one, since HDF5 does not compress strings.
    var = var.drop(columns="gene_symbol_harmonized", errors="ignore")
    for col in var.columns:
        if adata.var[col].dtype == bool:
            var[col] = var[col].astype("boolean")  # the genes without a source feature have no value
        elif var[col].dtype == object or isinstance(var[col].dtype, pd.StringDtype):
            var[col] = var[col].where(var[col].notna(), "")
    for col in ["original_feature_name", *MAPPING_COLS]:
        if col in var.columns and in_multi.any():
            joined = pd.Series(adata.var[col].astype(str).to_numpy()[in_multi]).groupby(pos[in_multi]).agg(
                lambda v: "|".join(dict.fromkeys(v)))
            var[col] = var[col].astype(object)
            var.loc[joined.index, col] = joined.to_numpy()
    # np.array copies: under pandas 3, to_numpy() hands out a read-only view
    ids = (np.array(var["gene_id_harmonized"], dtype=object) if "gene_id_harmonized" in var.columns
           else np.full(n_out, "", dtype=object))
    ids[:n_space] = space.index
    var["gene_id_harmonized"] = ids
    for col, values in (("in_source", per_gene > 0), ("n_source_features", per_gene.astype(np.int64))):
        preserve_column(var, col)
        var[col] = values
    names = np.r_[space["name"].to_numpy(), np.asarray(adata.var_names, dtype=object)[extra]]
    var.index = make_index_unique(pd.Index(names, dtype=object))

    if not var.index.is_unique:
        raise ValueError("gene names are not unique after laying the features on the gene space")
    out = ad.AnnData(X=X, obs=adata.obs, var=var, uns=adata.uns)

    merged = pd.DataFrame(columns=MERGED_COLS)
    if in_multi.any():
        idx = np.flatnonzero(in_multi)
        C = counts[:, idx]
        nz = (C != 0).astype(np.int32)
        two = np.asarray(((nz @ M[idx].astype(np.int32)) >= 2).sum(axis=0)).ravel()
        col = lambda c: (adata.var[c].astype(str).to_numpy()[idx] if c in adata.var.columns  # noqa: E731
                         else np.full(len(idx), "", dtype=object))
        merged = pd.DataFrame({
            "gene_id": gid[idx], "gene": var.index.to_numpy()[pos[idx]],
            "original_feature_name": col("original_feature_name"), "mapping_status": col("mapping_status"),
            "n_cells": np.asarray(nz.sum(axis=0)).ravel(), "total_counts": np.asarray(C.sum(axis=0)).ravel(),
            "n_cells_2plus": two[pos[idx]],
        })[MERGED_COLS].iloc[np.argsort(pos[idx], kind="stable")].reset_index(drop=True)

    stats = {
        "genes_in_source": int((per_gene > 0).sum()),
        "genes_merged": int((per_gene > 1).sum()),
        "features_merged": int(per_gene[per_gene > 1].sum()),
        "features_outside_gene_space": int(len(extra)),
        "gene_space": dict(stamp),
    }
    return out, stats, merged
