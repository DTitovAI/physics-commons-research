"""Integer-only certificate check for a triangle with three independent sources.
Usage: python3 verify.py certificate.json. Requires NumPy. No optimizer needed.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
import json, sys
import numpy as np


def law(p):
    # Direct summation over the ideal ordered triples, including unchanged draws.
    T = list(product(range(4), repeat=3))
    K = [[p / 4 + (1 - p) * (i == j) for j in range(4)] for i in range(4)]
    L = []
    for a, b, c in T:
        L.append(
            sum(
                [25, 1, 5][len({i, j, k}) - 1] * K[a][i] * K[b][j] * K[c][k]
                for i, j, k in T
            )
            / 256
        )
    assert sum(L) == 1
    return L


def vector(v, n):
    if (
        not isinstance(v, list)
        or len(v) != n
        or not all(type(t) == int and abs(t) < 10**15 for t in v)
    ):
        raise ValueError("bad integer vector")
    return np.array(v, dtype=np.int64)


def square(rows, n):
    R = np.stack([vector(t, n) for t in rows])
    if int(np.max(abs(R))) ** 2 * len(R) >= 2**63:
        raise ValueError("possible Gram overflow")
    return R.T @ R


# All word indices are little endian, i.e. the first listed output is least significant.
edges = [
    ("A", 0, 0),
    ("A", 1, 0),
    ("B", 0, 0),
    ("B", 0, 1),
    ("A", 0, 1),
    ("A", 1, 1),
    ("B", 1, 0),
    ("B", 1, 1),
    ("C", 0, 0),
    ("C", 0, 1),
    ("C", 1, 0),
    ("C", 1, 1),
]


def score(x):
    F = vector(x["pair"], 4096)
    G = vector(x["star"], 4096)
    L = square(x["two"], 1024)
    M = {int(k): square(t, 256) for k, t in x["conditional"].items()}
    if not all(0 <= c < 256 for c in M):
        raise ValueError("bad root word")
    upper = 4 * (
        int(max(abs(F)))
        + 2 * int(max(abs(G)))
        + int(abs(L).max())
        + max(int(abs(s).max()) for s in M.values())
    )
    if upper * 1152 >= 2**63:
        raise ValueError("possible orbit sum overflow")
    W = np.empty((256, 65536), dtype=np.int64)
    y = np.arange(65536)
    a, b, c, d, e, f, g, h = [(y // 4**i) % 4 for i in range(8)]
    G0 = G.reshape(-1, 4)
    gs = (4 * G0 - G0.sum(axis=1)[:, None]).ravel()
    for i in range(256):
        j, k, l, m = [i // 4**r % 4 for r in range(4)]
        u = a + 4 * c + 16 * j + 64 * f + 256 * h + 1024 * m
        v = a + 4 * f + 16 * g + 64 * h + 256 * k + 1024 * m
        left = a + 4 * c + 16 * d + 64 * j + 256 * l
        right = f + 4 * g + 16 * h + 64 * k + 256 * m
        W[i] = 4 * F[u] + gs[v] - 4 * L[left, right]
        if i in M:
            W[i] -= 4 * M[i].ravel()
    # Successive coset sums. At stage j add transpositions of the next symbol
    # with one of the preceding symbols, giving all 24 simultaneous relabelings.
    W = W.reshape(-1)
    for j in (1, 2, 3):
        T = W.copy()
        for i in range(j):
            perm = np.arange(4, dtype=np.int32)
            perm[i], perm[j] = j, i
            lut = np.array(
                [
                    sum(int(perm[k // (4**l) % 4]) * 4**l for l in range(6))
                    for k in range(4096)
                ],
                dtype=np.int32,
            )
            for k in range(0, 4096, 64):
                a = lut[k : k + 64, None] * 4096 + lut
                T[k * 4096 : (k + 64) * 4096] += W[a].ravel()
        W = T
    A = W.reshape((4,) * 12, order="F")
    labels = []
    for t, i, j in edges:
        r = "ABC".index(t)
        labels.append(frozenset([((r + 1) % 3, i), ((r + 2) % 3, j)]))

    def move(X, perm, mask):
        axes = [
            labels.index(frozenset((perm[s], j ^ (mask >> s & 1)) for s, j in t))
            for t in labels
        ]
        return X.transpose(axes)

    for s in (0, 1, 2):
        A = A + move(A, (0, 1, 2), 1 << s)
    A = A + move(A, (1, 0, 2), 0)
    A = A + move(A, (1, 2, 0), 0) + move(A, (2, 0, 1), 0)
    return int(A.min()), F


def verify(path, p=None):
    x = json.loads(Path(path).read_text())
    p = Fraction(x["replacement"]) if p is None else Fraction(p)
    if not (0 <= p <= 1):
        raise ValueError("noise outside unit interval")
    B, F = score(x)
    q = law(p)
    # Three-symbol words are read in reverse by itertools.product. The law is reflection symmetric.
    avg = sum(q[j] * q[k] * int(F[j + 64 * k]) for j, k in product(range(64), repeat=2))
    gap = Fraction(B, 4 * 1152) - avg
    print(
        json.dumps(
            dict(
                positive=gap > 0,
                replacement=str(p),
                assignments=4**12,
                transforms=1152,
                minimum_integer=B,
                mean=str(avg),
                exact_margin=str(gap),
            ),
            sort_keys=True,
        )
    )
    if gap <= 0:
        raise SystemExit(1)


if __name__ == "__main__":
    verify(*sys.argv[1:])
