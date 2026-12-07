"""LISI (Korsunsky et al. 2019) as harmonypy 2.0's compute_lisi computes it: the 3 x perplexity exact Euclidean
neighbours of each cell besides itself, weights exp(-beta d) on unsquared distances with beta found by the binary
search of LISI's utils.cpp (tolerance 1e-5, at most 50 updates), LISI = 1 / sum over labels of the squared weight sums.

The weights run in a numba kernel taken from sjbench/lisi.py (github.com/chansigit/scalable-benchmarking @ c2df0b3,
its exponential kernel), one cell per iteration over the given threads; the neighbours come from our eca-neighbors
(github.com/chansigit/eca-neighbors; scikit-learn's brute-force search before 0.6.13): exact, on the float32 embedding
with the squared distances summed in double, ties by index, the same for any number of threads. On 30,000 cells x 30
PCs: 1 s, where harmonypy took 180 s (0.6.4); the neighbour search is 5x faster than scikit-learn's (0.6.13).

Per-cell values equal harmonypy's (to 1e-12) unless cells coincide in the embedding (e.g. cells without counts in
the HVGs). Then which of the tied cells fill the last of the 90 places follows the cell order, not the
traversal of harmonypy's kd-tree, and a cell whose nearest neighbours are more than 30 coincident cells gets uniform
weights over them where harmonypy returns LISI 0. On 3ca/Young2018_kidney's `patient` trial (78 cells at one point)
the normalized iLISI before Harmony is 0.1480 (0.148420 in scikit-learn's order before 0.6.13), harmonypy's 0.148046;
on 40 recorded trials without such ties it is equal. Of 21 recorded trials replayed with 0.6.12 and 0.6.13, the two
of Young2018_kidney changed in the iLISI before Harmony only (`patient` above, `sample` 4.472 -> 4.471 raw)."""

from __future__ import annotations

import numba as nb
import numpy as np


@nb.njit(parallel=True, cache=False)
def _lisi_rows(I, D, codes, n_labels, log_perplexity, out):
    tol, max_iter = 1e-5, 50
    n, k = D.shape
    for r in nb.prange(n):
        Dm = np.empty(k)
        for j in range(k):
            Dm[j] = D[r, j] - D[r, 0]  # rows ascend: shift by the row minimum, P and H unchanged, no underflow
        P = np.empty(k)
        m = 1  # neighbours tied at the row minimum
        while m < k and Dm[m] == 0.0:
            m += 1
        if np.log(m) > log_perplexity + tol:
            # no beta reaches the perplexity: the beta -> inf limit, uniform over the tied neighbours
            for j in range(k):
                P[j] = 1.0 / m if j < m else 0.0
        else:
            b, bmin, bmax = 1.0, -np.inf, np.inf
            for it in range(max_iter + 1):  # a row that does not converge keeps its last weights, as utils.cpp
                sP, sDP = 0.0, 0.0
                for j in range(k):
                    P[j] = np.exp(-Dm[j] * b)
                    sP += P[j]
                    sDP += Dm[j] * P[j]
                H = np.log(sP) + b * sDP / sP
                for j in range(k):
                    P[j] /= sP
                Hd = H - log_perplexity
                if abs(Hd) <= tol or it == max_iter:
                    break
                if Hd > 0:
                    bmin = b
                    b = b * 2 if np.isinf(bmax) else (b + bmax) / 2
                else:
                    bmax = b
                    b = b / 2 if np.isinf(bmin) else (b + bmin) / 2
        W = np.zeros(n_labels)
        for j in range(k):
            W[codes[I[r, j]]] += P[j]
        s = 0.0
        for c in range(n_labels):
            s += W[c] * W[c]
        out[r] = 1.0 / s


def lisi(embedding: np.ndarray, labels, perplexity: float, threads: int) -> np.ndarray:
    """Per-cell LISI of `labels` on `embedding` (cells x dims)."""
    import eca_neighbors

    X = np.ascontiguousarray(embedding, dtype=np.float32)
    codes = np.unique(np.asarray(labels).astype(str), return_inverse=True)[1].astype(np.int64)
    # each cell's neighbours exclude the cell itself, duplicates included
    idx, dist = eca_neighbors.knn(X, int(3 * perplexity), num_threads=threads)
    nb.set_num_threads(min(threads, nb.config.NUMBA_NUM_THREADS))
    out = np.empty(X.shape[0])
    _lisi_rows(np.ascontiguousarray(idx, dtype=np.int64), np.ascontiguousarray(dist, dtype=np.float64), codes,
               int(codes.max()) + 1, float(np.log(perplexity)), out)
    return out
