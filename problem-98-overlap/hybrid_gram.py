"""Verify a quantized Cholesky factor with exact dense and sparse dot products."""
from math import floor, isqrt, log2

import numpy as np
from scipy import sparse
from scipy.linalg.lapack import dpotrf
from scipy.sparse.csgraph import reverse_cuthill_mckee
from scipy.sparse.linalg import eigsh


def propose(matrix, power, shift, bits):
    size = matrix.shape[0]
    dense = np.zeros((size, size), dtype=np.float64, order="F")
    entries = matrix.tocoo()
    dense[entries.row, entries.col] = np.ldexp(entries.data.astype(np.float64), -power)
    dense.flat[::size + 1] -= shift
    factor, info = dpotrf(dense, lower=True, clean=False, overwrite_a=True)
    del dense
    if info:
        return None

    small = np.zeros((size, size), dtype=np.int32)
    diagonal = np.empty(size, dtype=np.int64)
    edge_values, edge_indices, row_start = [], [], [0]
    # Each row's exact squared norm is obtained without overflowing int64.
    safe_cutoff = isqrt(((1 << 60) - 1) // size)
    candidate_cutoff = isqrt(((1 << 51) - 1) // size)
    for row in range(size):
        if row % 96 == 0:
            end = min(row + 96, size)
            panel = np.array(factor[row:end, :end], order="C", copy=True)
        rounded = np.rint(np.ldexp(panel[row % 96, :row + 1], bits))
        if not np.all(np.isfinite(rounded)) or np.max(np.abs(rounded)) >= 1 << 31:
            return None
        nums = rounded.astype(np.int64)
        diagonal[row] = nums[row]
        nums[row] = 0
        mag = np.abs(nums)
        bounded = nums[mag <= safe_cutoff]
        square_norm = int(bounded @ bounded) + sum(int(x) ** 2 for x in nums[mag > safe_cutoff])
        if square_norm + int(diagonal[row])**2 >= 1 << 61:
            return None
        if square_norm >= 1 << 52:
            larger = np.flatnonzero(mag > candidate_cutoff)
            order = larger[np.argsort(-mag[larger])]
            removed = np.cumsum(nums[order] ** 2)
            last = np.searchsorted(removed, square_norm - ((1 << 52) - 1))
            indices = np.sort(order[:last + 1])
            assert square_norm - int(removed[last]) < 1 << 52
            edge_indices.extend(indices.tolist())
            edge_values.extend(nums[indices].tolist())
            nums[indices] = 0
        small[row, :row + 1] = nums
        row_start.append(len(edge_indices))
    large = sparse.csr_matrix(
        (np.asarray(edge_values, dtype=np.int64), edge_indices, row_start),
        shape=(size, size),
    )
    return small, large, diagonal


def compress_columns(block):
    columns, indices = np.unique(block.indices, return_inverse=True)
    compressed = sparse.csr_matrix(
        (block.data, indices, block.indptr), shape=(block.shape[0], len(columns))
    )
    return columns, compressed


def residual(matrix, power, bits, factors, batch=320):
    """Test row diagonal dominance of the exact integer residual A*2^k - L*L'."""
    small, large, diagonal = factors
    size = matrix.shape[0]
    grid = 2 * bits - power
    assert grid >= 0 and int(abs(matrix.data).max()) << grid < 1 << 61
    sums = np.zeros(size, dtype=np.int64)
    diagonals = np.zeros(size, dtype=np.int64)
    for start in range(0, size, batch):
        end = min(start + batch, size)
        right_small = small[start:end, :end]
        right_float = np.asarray(right_small, dtype=np.float64, order="C")
        right_large = large[start:end, :end]
        right_cols, right_sparse = compress_columns(right_large)
        for i in range(start, size, batch):
            e = min(i + batch, size)
            left_small = small[i:e, :end]
            left_large = large[i:e, :end]
            # Cauchy-Schwarz bounds the sum of absolute products of any two
            # small rows by 2^52. Every binary64 dot is therefore an exact integer.
            left_float = np.asarray(left_small, dtype=np.float64, order="C")
            gram = (left_float @ right_float.T).astype(np.int64)
            # The sparse and diagonal corrections partition the remaining
            # products. Their total absolute magnitude is below 2^61.
            if left_large.nnz:
                cols, left_sparse = compress_columns(left_large)
                right = right_small[:, cols] + right_large[:, cols].toarray()
                gram += left_sparse @ right.T
            if right_large.nnz:
                gram += (right_sparse @ left_small[:, right_cols].T).T
            triangle = small[i:e, start:end] + large[i:e, start:end].toarray()
            mixed = triangle * diagonal[start:end]
            gram += mixed
            if i == start:
                gram += mixed.T
                gram.flat[::len(gram) + 1] += diagonal[i:e] ** 2
            error = (matrix[i:e, start:end].toarray() << grid) - gram
            absolute = np.abs(error)
            if int(absolute.max(initial=0)) * size >= 1 << 61:
                return None
            sums[i:e] += absolute.sum(axis=1)
            if i == start:
                diagonals[i:e] = error.diagonal()
            else:
                sums[start:end] += absolute.sum(axis=0)
    margin = int(np.min(2 * diagonals - sums))
    if margin <= 0:
        return None
    return dict(n=size, method="integer_gram", factor="dense_and_sparse_exact_dots",
                factor_bits=bits, sparse_coefficients=int(large.nnz), margin=margin,
                scale_power=62 - grid)


def verify_hybrid(matrix):
    order = reverse_cuthill_mckee(matrix, symmetric_mode=True)
    arranged = matrix[order, :][:, order]
    power = int(abs(arranged.data).max()).bit_length() + 2
    start = np.random.default_rng(4631).standard_normal(matrix.shape[0])
    lower_estimate = eigsh(
        arranged.astype(float) / (1 << power), k=1, which="SA", v0=start,
        return_eigenvectors=False, tol=5e-7, maxiter=1600,
    )[0]
    if lower_estimate <= 0:
        return None
    # This estimate only selects a proposed factor. Either exact residual
    # calculation by itself suffices for acceptance.
    shift = 2.0 ** floor(log2(.70 * lower_estimate))
    for bits in (29, 31):
        candidate = propose(arranged, power, shift, bits)
        if candidate is not None:
            verdict = residual(arranged, power, bits, candidate)
            del candidate
            if verdict is not None:
                return verdict
    return None
