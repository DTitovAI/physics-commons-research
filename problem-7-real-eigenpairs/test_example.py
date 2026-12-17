"""Exercise the data-dependent realness guard independently of NumPy dtype."""
from unittest.mock import patch
import numpy as np
import example

eig = np.linalg.eig

def run(mode):
    def wrapped(S):
        e, X = eig(S)
        assert np.all(e.imag == 0) and np.all(X.imag == 0)
        e, X = e.astype(complex), X.astype(complex)
        if mode == "e":
            e[0] += 1e-25j
        if mode == "X":
            X[0, 0] += 1e-25j
        return e, X
    with patch.object(np.linalg, "eig", wrapped):
        return example.main()

native = example.main()
forced = run("zero")
assert len(native) == len(forced) == 24
assert np.isrealobj(np.asarray(forced))
# Each run checks the contraction before returning the permuted factors.
for output in (native, forced):
    a, b, c = map(np.asarray, zip(*output))
    assert np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.all(np.isfinite(c))
for mode in ("e", "X"):
    try:
        run(mode)
    except ValueError as err:
        assert str(err) == "Expected real eigenvalues and eigenvectors"
    else:
        raise AssertionError(mode)
print("real-valued complex storage accepted; both imaginary perturbations rejected")
