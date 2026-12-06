"""Negative controls for the report checks and a direct single-triangle norm test."""

from copy import deepcopy
import numpy as np
from review import ROOT, audit, read, surplus, walls, F


def reject(operation):
    try:
        operation()
    except AssertionError:
        return
    raise AssertionError("A negative control was erroneously accepted")


def controls():
    r = read(ROOT / "bulk" / "proof.json")
    wrong = deepcopy(r)
    wrong["blocks"][-1] = deepcopy(wrong["blocks"][-2])
    reject(lambda: audit(ROOT / "bulk", wrong))
    weak = deepcopy(r)
    # A tiny but strictly positive margin must fail the passive charge test.
    for part in weak["blocks"]:
        if part["mask"] == 3:
            part["proofs"][0]["min_integer_margin"] = 1
    audit(ROOT / "bulk", weak)
    reject(lambda: surplus.credit("bulk", weak))
    s = read(ROOT / "walls" / "bulk.json")
    reject(lambda: walls(s["groups"], 9, [15, 15]))
    reject(lambda: walls(s["groups"], 9, [15, 31]))
    # The off-diagonal singlet-to-triplet triangle block has squared norm 1/2.
    # Construct on four spin halves, using 4*S_i.S_j=2*swap-I.
    eye = np.eye(16, dtype=np.int64)

    def exchange(i, j):
        return 2 * eye.reshape(2, 2, 2, 2, 16).swapaxes(i, j).reshape(16, 16) - eye

    q0 = 3 * eye + exchange(0, 1)
    q1 = 3 * eye + exchange(2, 3)
    sing = 4 * eye - q1
    for k in (2, 3):
        Y = exchange(0, k) + exchange(1, k)
        X = sing @ Y @ q1
        assert np.array_equal(X @ X.T, 128 * q0 @ sing)
    print(
        "Rejected a repeated parity, insufficient positive margins and two malformed masks."
    )
    print("Checked both off-diagonal triangle identities over the integers.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    controls()
