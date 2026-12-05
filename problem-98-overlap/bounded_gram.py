"""Disk-backed panel Cholesky proposals with a streamed exact Gram residual."""
from contextlib import ExitStack
from math import isqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import cholesky, solve_triangular
from scipy.sparse.csgraph import reverse_cuthill_mckee


def split_rows(values):
    """Separate coefficients until every dense row has squared norm below 2**52."""
    small = np.array(values, dtype=np.float64, order="C", copy=True)
    norms = np.einsum("ij,ij->i", small, small)
    rows, cols, entries = [], [], []
    # All summands are nonnegative integers. A sum strictly below 2**52
    # is exact; crossing the boundary cannot round it back below the boundary.
    for row in np.flatnonzero(norms >= 2**52):
        magnitudes = np.abs(values[row].astype(np.int64))
        # Drop only the largest coefficients needed for this row. Splitting
        # a few more coefficients changes running time, never the verdict.
        cutoff = max(isqrt((2**52 - 1) // len(magnitudes)), 2**24)
        while True:
            selected = np.flatnonzero(magnitudes > cutoff)
            small[row, selected] = 0
            if small[row] @ small[row] < 2**52:
                break
            cutoff //= 2
        rows.extend([row] * len(selected))
        cols.extend(selected.tolist())
        entries.extend(values[row, selected].tolist())
    if not entries:
        return values, small, None, None
    columns, local = np.unique(cols, return_inverse=True)
    tail = sparse.csr_matrix((np.asarray(entries, dtype=np.int64), (rows, local)),
                             shape=(len(values), len(columns)))
    return values, small, columns, tail


def exact_gram(left, right):
    all_right, small_right, cols_right, tail_right = right
    _, small_left, cols_left, tail_left = left
    # The sum of absolute products is below 2**52 by Cauchy-Schwarz.
    # Thus every binary64 multiplication and partial sum is an exact integer.
    gram = (small_left @ small_right.T).astype(np.int64)
    if tail_left is not None:
        gram += tail_left @ all_right[:, cols_left].astype(np.int64).T
    if tail_right is not None:
        gram += (tail_right @ small_left[:, cols_right].astype(np.int64).T).T
    return gram


def read_prefix(stream, rows, width):
    # Each row panel is stored transposed. Its first width factor columns
    # are contiguous on disk, independently of the panel's eventual length.
    stream.seek(0)
    values = np.fromfile(stream, dtype=np.int32, count=rows * width)
    return split_rows(values.reshape(width, rows).T)


def rounded_factor(values):
    if not np.isfinite(values).all() or np.max(np.abs(values)) >= 2**30:
        raise ArithmeticError("factor coefficient outside the checked range")
    return np.rint(values).astype(np.int32)


def verify_disk_gram(matrix, directory, tile=256, bits=29, shift_bits=17):
    """Certify the input by diagonal dominance of 2**grid * A - Q Q^T."""
    assert __debug__ and 16 <= tile <= 512
    assert matrix.dtype == np.int64 and matrix.shape[0] == matrix.shape[1]
    assert (matrix - matrix.T).nnz == 0
    n = matrix.shape[0]
    order = reverse_cuthill_mckee(matrix, symmetric_mode=True)
    a = matrix[order, :][:, order].tocsr()
    max_entry = max(abs(int(a.data.min())), abs(int(a.data.max())))
    power = max_entry.bit_length() + 2
    grid = 2 * bits - power
    assert grid >= 0 and (max_entry << grid) < 2**60
    reserve = 1 << (2 * bits - shift_bits)
    residual_sums = np.zeros(n, dtype=np.int64)
    diagonal = np.zeros(n, dtype=np.int64)
    row_norm_bound = np.zeros(n, dtype=np.int64)
    starts = range(0, n, tile)
    with ExitStack() as opened:
        streams = [opened.enter_context((Path(directory) / f"panel-{j}.bin").open("w+b"))
                   for j in starts]
        for j_index, j in enumerate(starts):
            je = min(j + tile, n)
            width = je - j
            right = read_prefix(streams[j_index], width, j) if j else None
            for i_index in range(j_index, len(starts)):
                i = starts[i_index]
                ie = min(i + tile, n)
                panel = (a[i:ie, j:je].toarray() << grid)
                if j:
                    left = right if i == j else read_prefix(streams[i_index], ie-i, j)
                    panel -= exact_gram(left, right)
                    del left
                if i == j:
                    shifted = panel.copy()
                    shifted.flat[::width + 1] -= reserve
                    # These floating operations only propose integer coefficients.
                    pivot = cholesky(shifted.astype(float), lower=True, check_finite=False)
                    q = rounded_factor(np.tril(pivot))
                else:
                    q = rounded_factor(solve_triangular(
                        pivot, panel.T.astype(float), lower=True, check_finite=False).T)
                # Use an exact, upward-rounded bound on every prefix row norm.
                # For n=37037, coefficients <= 2**30 make even the sum
                # of all squared coarse coefficients fit comfortably in int64.
                coarse = (np.abs(q.astype(np.int64)) + 4095) >> 12
                assert n * (2**18 + 1)**2 < 2**62
                row_norm_bound[i:ie] += np.einsum("ij,ij->i", coarse, coarse)
                assert int(row_norm_bound[i:ie].max()) < 2**36
                # Hence each factor row has squared norm < 2**60. All
                # integer Gram sums, including mixed corrections, fit in int64.
                current = split_rows(q)
                if i == j:
                    right_current = current
                panel -= exact_gram(current, right_current)
                stream = streams[i_index]
                stream.seek(0, 2)
                np.ascontiguousarray(q.T).tofile(stream)
                absolute = np.abs(panel)
                if int(absolute.max()) * (n + 2) >= 2**61:
                    raise ArithmeticError("residual outside checked row-sum range")
                residual_sums[i:ie] += absolute.sum(axis=1)
                if i == j:
                    diagonal[i:ie] = panel.diagonal()
                else:
                    residual_sums[j:je] += absolute.sum(axis=0)
            if j_index % 20 == 0:
                print(f"Finished factor columns {je}/{n}", flush=True)
        stored_bytes = sum(stream.seek(0, 2) for stream in streams)
    margin = int((2 * diagonal - residual_sums).min())
    if margin <= 0:
        raise ArithmeticError(f"exact residual is not strictly diagonally dominant: {margin}")
    return dict(order=n, positive_definite=True, positivity_recomputed=True,
                grid=grid, factor_bits=bits, shift_bits=shift_bits,
                min_integer_margin=margin, factor_disk_bytes=stored_bytes, tile=tile)
