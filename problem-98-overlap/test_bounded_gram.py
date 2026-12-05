"""Small independent integer checks of the tiled proof and its disk layout."""
import tempfile
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import reverse_cuthill_mckee

from bounded_gram import exact_gram, split_rows, verify_disk_gram


def main():
    assert __debug__
    rng = np.random.default_rng(1754)
    a = rng.integers(-4000000, 4000001, (9, 1500), dtype=np.int32)
    b = rng.integers(-4000000, 4000001, (6, 1500), dtype=np.int32)
    a[::2, 17], b[1::2, 17] = 165000000, -167000000
    a[0] //= 512
    b[0] //= 512
    observed = exact_gram(split_rows(a), split_rows(b))
    assert np.array_equal(observed, a.astype(object) @ b.astype(object).T)

    n, tile = 97, 16
    v = rng.integers(-6, 7, (n, n), dtype=np.int64)
    a = sparse.csr_matrix(v @ v.T + 1000 * np.eye(n, dtype=np.int64))
    perm = reverse_cuthill_mckee(a, symmetric_mode=True)
    with tempfile.TemporaryDirectory() as tmp:
        proof = verify_disk_gram(a, tmp, tile=tile)
        q = np.zeros((n, n), dtype=np.int64)
        for start in range(0, n, tile):
            end = min(start+tile, n)
            raw = np.fromfile(Path(tmp) / f"panel-{start}.bin", dtype=np.int32)
            q[start:end, :end] = raw.reshape(end, end-start).T
        assert np.array_equal(q, np.tril(q))
        q = q.astype(object)
        r = a[perm, :][:, perm].toarray().astype(object) * 2**proof["grid"] - q @ q.T
        assert proof["min_integer_margin"] == min(2*r.diagonal() - abs(r).sum(axis=1))
    wrong = a.copy()
    wrong[91, 91] = -1
    with tempfile.TemporaryDirectory() as tmp:
        try:
            verify_disk_gram(wrong, tmp, tile=tile)
        except (ArithmeticError, np.linalg.LinAlgError):
            pass
        else:
            raise AssertionError("accepted a matrix with negative diagonal")
    print("Exact mixed dot products, independent dense residual margin and negative control passed.")


if __name__ == "__main__":
    main()
