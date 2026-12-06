"""Turn the verified integer residual margins into physical bounds for triplet occupations."""

from fractions import Fraction as F
import json
from pathlib import Path

# Values are in units of 1e-7 per occupied passive dimer, in ascending mask-bit order.
SHARES = {"walls": (105, 30, 105), "bulk": (1, 4, 21)}


def margin(b):
    assert len(b["proofs"]) == 1
    p = b["proofs"][0]
    if "grid" in p:
        assert (
            p["order"] == b["dimension"]
            and p["positive_definite"]
            and p["positivity_recomputed"]
        )
        m = p["min_integer_margin"]
        k = p["grid"]
    else:
        assert p["method"] == "integer_gram" and p["n"] == b["dimension"]
        m = p["margin"]
        k = 62 - p["scale_power"]
    assert k >= 0 and m > 0
    # Coupled product columns have squared length 1 or 2. Spin reversal adds at most a factor 2.
    return F(m, 4 * (1 << k) * b["denominator"])


def floors(report):
    assert len(report["blocks"]) == 16
    return [
        min(margin(b) for b in report["blocks"] if b["mask"] == i) for i in range(8)
    ]


def credit(name, report):
    terms = [F(t, 10**7) for t in SHARES[name]]
    assert min(terms) >= 0
    for mask, bound in enumerate(floors(report)):
        charge = sum(v for j, v in enumerate(terms) if (mask >> j) & 1)
        assert charge <= bound, (name, mask, charge, bound)
    return sum(terms)


def implications(archive):
    v = credit("walls", archive["walls"])
    u = credit("bulk", archive["bulk"])
    c = F(173, 200)
    t = F(153949, 250000)
    d = F(9, 5000) + v
    sigma = F(63, 500000) - u
    passive_only = c * t / (c + sigma)
    q = F(9, 200)
    c = 1 - 4 * q
    e = (c * t + sigma * q) / (c + sigma)
    g = F(int(e * 10**6), 10**6)
    gap = c - (c + sigma) * (g - q) / (t - q)
    assert gap > 0 and 0 < sigma < F(63, 500000)
    assert d == F(1824, 10**6) and d / F(4, 25) == F(57, 5000)
    return dict(
        shares_per_ten_million=SHARES,
        coefficient_D=str(d),
        strict_wall_ratio=str(d / F(4, 25)),
        reduced_loss=str(sigma),
        anchor_g=str(q),
        anchor_coefficient=str(c),
        vertical_only_endpoint=str(passive_only),
        exact_g=str(e),
        rounded_g=str(g),
        gap=str(gap),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for name in SHARES:
        r = json.loads(
            (Path(__file__).resolve().parent / name / "proof.json").read_text()
        )
        print(
            name,
            "lower bounds in millionths",
            [round(float(v) * 10**6, 6) for v in floors(r)],
        )
