"""Find a small rational distribution satisfying all disjoint-head identities."""

import proj as p
import numpy as np
from scipy.linalg import qr
from scipy.optimize import linprog
from fractions import Fraction as Q
from flint import fmpz_mat
import json, sys, os

p.init()

if not os.path.exists("eqs.npz"):
    p.buildr()
z = np.load("eqs.npz")
M, w, ix, b, N, v, iy, c = z.values()
t = Q(sys.argv[1])
u = 1 - t
prob = [(1 + k * u * u / 4 + l * u**3) / 64 for k, l in [(9, 3), (1, -1), (-3, 1)]]


def cl(t):
    return len({t % 4, t // 4 % 4, t // 16}) - 1


vals = [int(n) * prob[cl(int(i) % 64)] * prob[cl(int(i) // 64)] for n, i in zip(b, w)]
E = N.astype("i8") * (24 // c)[:, None]
D = 4 * E - E[iy[(v // 4 * 4)[:, None] + np.arange(4)]].sum(1)
A = np.vstack([M, D])
rhs = vals + [Q(0)] * len(v)
B = A / p.m
y = np.array(list(map(float, rhs)))
B = B / np.maximum(abs(B).max(1), 1.0e-12)[:, None]
y = y / np.maximum(abs(A / p.m).max(1), 1.0e-12)
_, R, J = qr(B.T, mode="economic", pivoting=True)
J = J[: np.count_nonzero(abs(np.diag(R)) > 1.0e-7)]
print(len(J), t, flush=True)
for k in range(4):
    costs = np.zeros(p.n) if k == 0 else np.random.default_rng(10 + k).random(p.n)
    sol = linprog(
        costs,
        A_eq=B[J],
        b_eq=y[J],
        method="highs-ds",
        options={
            "primal_feasibility_tolerance": 1.0e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )
    print(k, sol.message, flush=True)
    if not sol.success:
        break
    idx = np.where(sol.x > 1e-11)[0]
    print(len(idx), np.max(abs(B @ sol.x - y)), min(sol.x[idx]), flush=True)
    _, R, I = qr(B[:, idx].T, mode="economic", pivoting=True)
    I = I[: len(idx)]
    if min(abs(np.diag(R))) < 1e-9:
        continue
    den = 1
    import math

    for h in rhs:
        den = math.lcm(den, h.denominator)
    z = fmpz_mat(A[I][:, idx].tolist()).solve(
        fmpz_mat([[int(rhs[i] * den)] for i in I])
    )
    xs = [Q(str(z[i, 0])) / den for i in range(len(idx))]
    if min(xs) <= 0:
        continue
    if any(
        sum(int(a) * v for a, v in zip(row, xs)) != b1
        for row, b1 in zip(A[:, idx], rhs)
    ):
        continue
    out = []
    for i, v1 in zip(idx, xs):
        r = int(p.x[i])
        a = "".join(
            str((r >> 2 * j) & 3) for j in [0, 4, 1, 5, 2, 3, 6, 7, 8, 9, 10, 11]
        )
        out.append([a, str(int(p.m[i]) * v1)])
    assert sum(Q(q) for a, q in out) == 1
    print("exact", len(out), out[:1])
    with open(sys.argv[2], "w") as f:
        json.dump({"independent": str(t), "weights": out}, f, indent=1)
        f.write("\n")
    break
