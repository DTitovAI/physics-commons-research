"""A rigorous endpoint-error corollary, conditional on the exact certificate."""

import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def upper(a):
    # Triangle inequality with 128-bit upward enclosures.
    if type(a) is int:
        return F(abs(a))
    assert len(a) == 8 and not any(a[1::2])
    Q = 1 << 128
    return F(
        sum(
            abs(v) * (math.isqrt(k * Q**2) + int(k > 1))
            for k, v in zip((1, 2, 3, 6), a[::2])
        ),
        Q,
    )


doc = json.loads(
    Path(
        sys.argv[1] if len(sys.argv) > 1 else "submission/certificate.json"
    ).read_bytes()
)
(cell,) = doc["cells"]
st = cell["storage"]
B = F(*doc["bound"])
cap = F(1, 70)
total = F()
for mon, coeff in st["terms"]:
    assert all(0 <= i < 12 for i in mon)
    assert sum((1 - 2 * (i % 2)) * (i // 4 + 1) for i in mon) == 0
    assert sum((1 - 2 * (i % 2)) for i in mon if i % 4 >= 2) == 0
    m = sum(i % 4 >= 2 for i in mon)
    if m == 0:
        assert type(coeff) is int
        weight = F(len(mon) ** 2, 2)
    else:
        assert m >= 2
        weight = cap ** (m - 2)
    total += weight * upper(coeff) / st["den"]
assert total < 140 and B > F(353118, 100000)
print("Certified upper estimate on C", total)
print("C < 140 for 0 <= epsilon <= 1/70")
for eps, threshold in [(cap, F(7, 2)), (F(1, 100), F(3517, 1000))]:
    value = B - 140 * eps**2
    assert value > threshold
    print("epsilon <=", eps, "implies exposure >", threshold, "via", value)
