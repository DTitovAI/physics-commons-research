"""Quantitative use of the ten-complete-dimer fragment from the preceding result."""

import json, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from review import PRE, ROOT, ids, read, overlap_verify, prove
from results import audit
from surplus import floors


def check(fresh):
    p = PRE / "paired"
    s = read(p / "bulk.json")
    rec = read(p / s["parent"])
    old = read(p / "proof.json")
    report = read(fresh)
    assert ids(old) == ids(report)
    expected = F(630186, 10**6), F(415, 10000), F(1, 5000), F(1), F(0)
    assert audit("paired", p, report) == audit("paired", p, old) == expected
    assert len(rec["points"]) == 10 and not rec["extra"]
    groups = tuple(tuple(map(tuple, u)) for u in s["groups"])
    assert len(groups) == 10 and all(len(v) == 2 for v in groups)
    prove.enable()
    cell = overlap_verify.local_base(rec, groups)
    assert cell.passive == [4, 5, 8]
    overlap_verify.dimer_weights([groups[8]], 1)
    total = 0
    for i in range(8):
        states, z = cell.states(i)
        assert not np.any(z % 2)
        assert np.all((((states >> 16) & 3) != 0) == bool(i & 4))
        total += len(states)
    assert total == 184755
    # With no free spins and ten dimers, z is even. The coupled product
    # columns have norm one, so the spin-flip columns have squared norm <=2.
    charge = F(28027, 10**9)
    for data in (old, report):
        assert min(2 * r for r in floors(data)[4:]) >= charge
    r = 1 + expected[2] - charge
    x, y = expected[0] / r, expected[1] / r
    E = F(read(ROOT / "results.json")["with_residual_margins"]["exact_g"])
    G = F(63, 100)
    assert E == F(504958273, 820123400) < G < x
    h = y + (F(9, 100) - y) * (x - G) / (x - E)
    h0 = F(41755, 10**6)
    assert h == F(24604495664837653, 589258638165868550) > h0
    # Reuse the planar certificate by normalizing its shift.
    p = PRE / "plane"
    t, zero, lift, unit, constant = audit("plane", p, read(p / "proof.json"))
    assert (zero, unit, constant) == (0, 1, 0)
    c = 1 - G * (1 + lift) / t
    assert c == F(8849, 796475)
    gap = c * (1 - h0 / h)
    assert gap > 0
    return dict(
        g=str(G),
        h=str(h0),
        endpoint_h=str(h),
        gap=str(gap),
        charge=str(charge),
        x=str(x),
        y=str(y),
        paired_nonvacuum_dimension=total,
    )


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    v = check(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "paired-replay.json")
    print(json.dumps(v, indent=2))
    if (ROOT / "interlayer.json").exists():
        assert read(ROOT / "interlayer.json") == v
