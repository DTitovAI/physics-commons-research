"""Prove the entire noise region by rational arithmetic.
The input must be the freshly computed JSON output of audit.py.
"""

import json, sys
from fractions import Fraction as Q
from math import factorial
from itertools import product
from pathlib import Path


# A homogeneous polynomial of degree d has key (a,b,c) for x^a y^b z^c h^(d-a-b-c).
# We only add terms of equal degree. The fourth variable is slack.
def add(*args):
    out = {}
    for a in args:
        for k, v in a.items():
            out[k] = out.get(k, 0) + v
    return out


def mul(*args):
    out = {(0, 0, 0): Q(1)}
    for a in args:
        if not isinstance(a, dict):
            a = {(0, 0, 0): a}
        new = {}
        for (i, j, k), v in out.items():
            for (l, m, n), w in a.items():
                key = (i + l, j + m, k + n)
                new[key] = new.get(key, 0) + v * w
        out = new
    return out


def region(rep):
    T = Q(59, 2500)
    W = Q(297, 5000)
    S = Q(353, 10000)
    if not rep["positive"] or T != Q(rep["replacement"]) or W != Q(rep["white_max"]):
        raise ValueError("endpoint mismatch")
    B = Q(rep["minimum_integer"], 4608)
    M = rep["quadratic_form"]
    H = {(1, 0, 0): 1, (0, 1, 0): 1, (0, 0, 1): 1, (0, 0, 0): 1}
    U = add(H, {(1, 0, 0): -T})
    V = add(H, {(0, 1, 0): -W})
    R = add(H, {(0, 0, 1): -S})
    # u=1-Tx, v=1-Wy, r=1-Sz. q=[1 + v*(k*r*u^2+l*r^2*(3+r)*u^3)/4]/64.
    pairs = mul(V, R, U, U, H, H, H)
    triples = mul(V, R, R, add(mul(3, H), R), U, U, U)
    q = [
        mul(Q(1, 64), add(mul(*([H] * 7)), mul(Q(k, 4), pairs), mul(Q(l, 4), triples)))
        for k, l in [(9, 3), (1, -1), (-3, 1)]
    ]
    if add(*(mul(k, qi) for k, qi in zip([4, 36, 24], q))) != mul(*([H] * 7)):
        raise ArithmeticError("normalisation")
    G = add(
        mul(B, *([H] * 14)),
        *(mul(-M[i][j], q[i], q[j]) for i, j in product(range(3), repeat=2)),
    )
    coeff = {}
    for i in range(15):
        for j in range(15 - i):
            for k in range(15 - i - j):
                h = 14 - i - j - k
                coeff[i, j, k, h] = (
                    G.get((i, j, k), Q(0))
                    * factorial(i)
                    * factorial(j)
                    * factorial(k)
                    * factorial(h)
                    / factorial(14)
                )
    if (
        len(coeff) != 680
        or coeff[14, 0, 0, 0] != Q(rep["exact_margin"])
        or coeff[0, 14, 0, 0] != Q(rep["bernstein"][-1])
    ):
        raise ArithmeticError("margin mismatch")

    def gap(v):
        p = [v * a + (1 - v) / 64 for a in (Q(1, 8), Q(0), Q(1, 48))]
        return B - sum(M[i][j] * p[i] * p[j] for i, j in product(range(3), repeat=2))

    v0 = Q(3, 4) * (1 - W)
    affine = [gap(v0), 2 * gap((v0 + 1) / 2) - (gap(v0) + gap(Q(1))) / 2, gap(Q(1))]
    if affine[0] != coeff[0, 14, 0, 0]:
        raise ArithmeticError("visibility endpoint")
    m = min(coeff.values())
    ok = min(m, min(affine)) > 0
    print(
        json.dumps(
            dict(
                independent_max=str(T),
                joint_max=str(W),
                source_max=str(S),
                positive=ok,
                visibility_min=str(v0),
                visibility_coefficients=list(map(str, affine)),
                minimum_coefficient=str(m),
                minimizing_index=list(min(coeff, key=coeff.get)),
                coefficient_count=len(coeff),
                source_margin=str(coeff[0, 0, 14, 0]),
                coefficients_x_y_z_slack_value=[
                    [*idx, str(v)] for idx, v in coeff.items()
                ],
            )
        )
    )
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    region(json.loads(Path(sys.argv[1]).read_text()))
