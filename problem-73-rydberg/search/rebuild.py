"""Optional numerical rediscovery of the stationary three-atom bound.

Build kernel.cpp in this directory first. For verification only, skip this
program entirely. A machine-independent exact certificate accompanies it.
"""

import ctypes as ct
import functools
import hashlib
import itertools
import json
import math
import os
import time
from collections import defaultdict
from fractions import Fraction as Fr
from math import lcm, sqrt
from pathlib import Path

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
import scipy.sparse.linalg as sl

# State and optical charges, conjugation and normal forms for real parts.
cache = functools.lru_cache(None)


def keys(m):
    return (
        sum((1 - 2 * (i % 2)) * (1 + i // 4) for i in m if i < 12),
        sum((1 - 2 * (i % 2)) for i in m if i % 4 >= 2 or i >= 12),
        sum(4 <= i < 8 or i >= 12 for i in m) % 2,
    )


def ff(m):
    return sum((i % 4 >= 2) for i in m)


def isred(m):
    return all(i not in m or i + 1 not in m for i in [0, 4, 8, 12])


def mons(d):
    for j in range(1, d + 1):
        for m in itertools.combinations_with_replacement(range(12), j):
            if isred(m):
                yield m


def star(m):
    return tuple(sorted(i ^ 1 for i in m))


def canon(m):
    return min(m, star(m))


@cache
def red(m):
    for i in (0, 4, 8, 12):
        if i in m and i + 1 in m:
            u = list(m)
            u.remove(i)
            u.remove(i + 1)
            a = red(tuple(u))
            if i == 12:
                return a
            b = red(tuple(sorted(u + [i + 2, i + 3])))
            return a + tuple((j, -v) for j, v in b)
    return ((canon(m), 1),)


def chargeblocks(d):
    B = defaultdict(list)
    for m in mons(d):
        if not ff(m):
            continue
        for u in [(), (12,)]:
            key = keys(m + u)
            if key[1] >= 1:
                B[key].append(m + u)
    return list(B.values())


def storages(d):
    return [m for m in mons(2 * d) if keys(m) == (0, 0, 1) and m < star(m)]


def diff(m, scaled=False):
    v = defaultdict(float)
    for j, i in enumerate(m):
        j0 = i // 4 + 1
        k = -1 if i % 4 < 2 else 1
        u = 12 + int((i % 2 == 0) == (k < 0))
        a = tuple(sorted(m[:j] + (i ^ 2,) + m[j + 1 :])) + (u,)
        fac = (j0 if k < 0 else 1) if scaled else sqrt(j0)
        for b, t in red(a):
            v[b] += t * fac * k / 2
    return {k: t for k, t in v.items() if t}


def shape(B, F):
    f = [len(b) for b in B]
    print(
        "sizes",
        len(F),
        len(B),
        sum(f),
        max(f),
        sum(k * (k + 1) // 2 for k in f),
        sum(k**3 for k in f),
        flush=True,
    )


def build(B, F):
    pos = {}

    def num(m):
        return pos.setdefault(m, len(pos))

    co = {num((i, i + 1)): w / 8 for i, w in zip((2, 6, 10), (3, 3, 1))}
    rows = []
    cols = []
    data = []
    q = []
    for j, m in enumerate(F):
        for t, w in diff(m).items():
            rows.append(j)
            cols.append(num(t))
            data.append(w)
        q.append(-2.0 if not ff(m) else 0.0)
    j = len(q)
    for b in B:
        for i, m in enumerate(b):
            a = star(m)
            for l in range(i + 1):
                x = tuple(sorted(a + b[l]))
                for t, w in red(x):
                    rows.append(j)
                    cols.append(num(t))
                    data.append(-w * (sqrt(2.0) if i != l else 1.0))
                j += 1
    c = np.zeros(len(pos))
    for k, v in co.items():
        c[k] = v
    rhs = np.zeros(j)
    rhs[: len(q)] = q
    A = sp.csc_matrix((data, (rows, cols)), shape=(j, len(pos)))
    A.eliminate_zeros()
    print("A", A.shape, A.nnz, time.ctime(), flush=True)
    return A, rhs, c, pos


def counts(m):
    return tuple(sum(i // 4 == k for i in m) for k in range(3))


def phase(m):
    return tuple(sum((1 - 2 * (i % 2)) for i in m if i // 4 == k) for k in range(3))


def order(m):
    return len(m) - (m[-1] >= 12)


def cover(B):
    span = set()
    for b in B:
        for j, m in enumerate(b):
            a = star(m)
            for f in b[: j + 1]:
                p = tuple(sorted(a + f))
                if p[-2:] == (12, 13):
                    p = p[:-2]
                if isred(p):
                    span.add(canon(p))
    return span


# Restrict higher degrees to selected sign patterns and phase sectors.
def makeB(mode):
    B = chargeblocks(6)
    g = defaultdict(list)
    for b in B:
        for m in b:
            u, v, w = phase(m)
            a, f, c = counts(m)
            r, s, k = keys(m)
            t = a + f + c
            if t <= 4 or (
                t <= 6
                and c <= 2
                and a <= 5
                and f <= 5
                and s <= 3
                and -3 <= r <= 5
                and (
                    t <= 5
                    or abs(r - 1) <= 2
                    or u * v <= 0
                    and v * w <= 0
                    and u * w >= 0
                )
            ):
                g[keys(m)].append(m)
    for m in mons(8):
        if len(m) < 7 or not ff(m):
            continue
        u, v, w = phase(m)
        a, f, c = counts(m)
        t = a + f + c
        alt = u * v <= 0 and v * w <= 0 and u * w >= 0
        pure = abs(u) + abs(v) + abs(w) == t
        if c > 2 or a > 6 or f > 5:
            continue
        for U in [(), (12,)]:
            r, s, k = keys(m + U)
            if not (-2 <= r <= 4 and 1 <= s <= 3):
                continue
            if t == 7:
                if (
                    alt
                    and (pure or (a >= 2 and f >= 2) or (a >= 4 and f >= 1))
                    and (abs(r - 1) <= 2 or pure)
                ):
                    g[(r, s, k)].append(m + U)
            if t == 8:
                if alt and pure and abs(r) <= 2:
                    g[(r, s, k)].append(m + U)
                elif (
                    mode >= 2
                    and alt
                    and abs(r) <= 2
                    and s <= 2
                    and a >= 3
                    and f >= 2
                    and (mode >= 3 or abs(u) + abs(v) + abs(w) >= 4)
                ):
                    g[(r, s, k)].append(m + U)
    return list(g.values())


def allF(span):
    cand = set()
    for x in span:
        if x[-1] < 12:
            continue
        cu = x[-1]
        for j, i in enumerate(x[:-1]):
            if (i % 4 in (0, 3)) != (cu == 12):
                continue
            t = tuple(sorted(x[:j] + (i ^ 2,) + x[j + 1 : -1]))
            if isred(t):
                cand.add(canon(t))
        # x from differentiated y turning into g and contracting
        if ff(x) == 3 or len(x) <= 9:
            for j in [0, 4, 8]:
                t = tuple(sorted(x[:-1] + (j + (cu == 12), j + 2 + (cu != 12))))
                if isred(t):
                    cand.add(canon(t))
    cand.update(m for m in storages(6) if not ff(m))
    # pure g terms have no direct nonlinear derivatives, generate independently
    for i in range(-16, 17):
        for k in range(-10, 11):
            if (i + 3 * k) % 2:
                continue
            j = -(i + 3 * k) // 2
            if not j % 2 or abs(i) + abs(j) + abs(k) > 17:
                continue
            if not any(
                phase(a) == (i, j, k) or phase(a) == (-i, -j, -k)
                for a in cand
                if ff(a) == 2
            ):
                continue
            cand.add(
                canon(
                    tuple(
                        t
                        for z, p in enumerate((i, j, k))
                        for t in [z * 4 + (p < 0)] * abs(p)
                    )
                )
            )
    return [
        m
        for m in sorted(cand)
        if keys(m) == (0, 0, 1) and all(t in span or ff(t) == 1 for t in diff(m))
    ]


def get(B):
    span = cover(B)
    F = allF(span)
    print(
        "span",
        len(span),
        len(F),
        "target",
        [phase(m) for m in F if not ff(m)],
        flush=True,
    )
    return F


# Infeasible-start primal-dual method using Nesterov-Todd scaling.
# Variables x are moments, S their moment matrices, Z the dual Gram
# matrices, and w the coefficients of the storage in real-part notation.
# kernel.cpp constructs the symmetric Schur complement in the moment chart.
lib = ct.CDLL(str(Path(__file__).resolve().with_name("kernel.dylib")))


def ptr(x):
    return ct.c_void_p(x.ctypes.data)


def sym(x):
    return (x + x.T) * 0.5


class SDP:
    def __init__(self, B, F, custom=None):
        self.B = B
        self.F = F
        shape(B, F)
        A, r, c, pos = build(B, F) if custom is None else custom
        f = len(F)
        self.pos = pos
        self.A = A[:f, :].toarray()
        self.r = r[:f]
        self.c = c
        self.n = len(c)
        self.f = f
        self.b = np.array(list(map(len, B)), np.int32)
        self.N = sum(map(len, B))
        self.t = np.r_[0, np.cumsum(self.b * (self.b + 1) // 2)].astype("int32")
        self.i = [np.tril_indices(n) for n in self.b]
        self.fct = np.concatenate([np.where(i == j, 1.0, sqrt(2.0)) for i, j in self.i])
        self.M = (-A[f:]).tocsr()
        self.M.sort_indices()
        self.M.data /= self.fct.repeat(np.diff(self.M.indptr))
        self.mt = self.M.T.tocsr() @ sp.diags(self.fct**2)
        self.mt = self.mt.tocsr()

    def unpack(self, v):
        out = []
        for n, ij, s, e in zip(self.b, self.i, self.t, self.t[1:]):
            m = np.empty((n, n))
            m[ij] = v[s:e]
            m.T[ij] = v[s:e]
            out.append(m)
        return out

    def pack(self, m):
        return np.concatenate([a[ij] for a, ij in zip(m, self.i)])

    def H(self, W):
        M = self.M
        assert all(q.dtype == np.int32 for q in (M.indices, M.indptr, self.b, self.t))
        wr = np.concatenate([np.pad(v.ravel(), (0, len(v))) for v in W])
        H = np.zeros((self.n, self.n))
        lib.schur(
            self.n,
            len(self.B),
            ptr(self.b),
            ptr(self.t),
            ptr(M.indptr),
            ptr(M.indices),
            ptr(M.data),
            ptr(wr),
            ptr(H),
            max(1, min(8, int(os.getenv("T", "4")))),
        )
        return H + H.T

    def run(self):
        c, A, r, M, mt, n, f, N, b = (
            self.c,
            self.A,
            self.r,
            self.M,
            self.mt,
            self.n,
            self.f,
            self.N,
            self.b,
        )
        x = np.zeros(n)
        w = np.zeros(f)
        I = [np.eye(k) for k in b]
        S = [i * 0.15 for i in I]
        Z = [i * (1 / np.sqrt(N)) for i in I]
        jj = np.where(M.getnnz(axis=0) == 0)[0]
        zv = jj[
            la.qr(A[:, jj], pivoting=True, mode="economic")[2][
                np.linalg.matrix_rank(A[:, jj]) :
            ]
        ]
        start = time.time()
        for it in range(28):
            rp = M @ x - self.pack(S)
            ra = r - A @ x
            rd = c - mt @ self.pack(Z) - A.T @ w
            mu = sum(np.sum(s * z) for s, z in zip(S, Z)) / N
            err = max(np.max(abs(q)) for q in (rp, ra, rd))
            print(
                f"{it:2d} {time.time() - start:7.2f}   {c @ x:.10f}  {r @ w:.10f}   mu {mu:.1e} err {err:.1e}",
                flush=True,
            )
            if it == 27:
                return np.r_[-w, self.pack(Z) * self.fct]
            D = []
            P = []
            W = []
            V = []
            U = []
            Si = []
            for s, z in zip(S, Z):
                L = np.linalg.cholesky(s)
                lam, u = np.linalg.eigh(sym(L.T @ z @ L))
                d = np.sqrt(np.maximum(lam, 1e-25))
                pp = (L @ u) / np.sqrt(d)
                v = np.linalg.inv(pp)
                P.append(pp)
                D.append(d)
                V.append(v)
                W.append(sym(v.T @ v))
                Si.append(sym((v.T / d) @ v))
            H = self.H(W)
            H[zv, zv] = 1.0
            a = 1 / np.maximum(np.sqrt(np.maximum(H.diagonal(), 0)), 1e-7)
            a[H.diagonal() == 0] = 1
            e = 1 / np.linalg.norm(A * a, axis=1)
            h = np.empty((n + f, n + f), order="F")
            h[:n, :n] = H * a[None, :] * a[:, None]
            h[n:, :n] = A * a[None, :] * e[:, None]
            h[:n, n:] = h[n:, :n].T
            h[n:, n:] = 0.0
            lu = la.lu_factor(h, check_finite=False, overwrite_a=True)

            def solveh(b1, b2):
                v = la.lu_solve(lu, np.r_[a * b1, e * b2], check_finite=False)
                return v[:n] * a, -v[n:] * e

            const = -c - mt @ self.pack(
                [sym(w @ ds @ w) for w, ds in zip(W, self.unpack(rp))]
            )

            def direction(T):
                rhs = const if T is None else const + mt @ self.pack(T)
                dx, ww = solveh(rhs, ra)
                ds = self.unpack(M @ dx + rp)
                dz = [-z - sym(w @ d @ w) for z, w, d in zip(Z, W, ds)]
                if T is not None:
                    dz = [z + t for z, t in zip(dz, T)]
                return dx, ww - w, ds, dz

            def limits(S, ds, Z, dz):
                l1 = 1.0
                l2 = 1.0
                for v, p, d, g, t in zip(V, P, D, ds, dz):
                    a = v / np.sqrt(d[:, None])
                    u = p / np.sqrt(d)
                    l1 = max(l1, -np.linalg.eigvalsh(sym(a @ g @ a.T))[0])
                    l2 = max(l2, -np.linalg.eigvalsh(sym(u.T @ t @ u))[0])
                return 1 / l1, 1 / l2

            ds, dz = direction(None)[2:]
            ap, ad = limits(S, ds, Z, dz)
            mup = (
                sum(
                    np.sum((s + ap * g) * (z + ad * t))
                    for s, z, g, t in zip(S, Z, ds, dz)
                )
                / N
            )
            sigma = min(0.85, max(0.01, (mup / mu) ** 3))
            T = []
            for v, p, d, g, t, si in zip(V, P, D, ds, dz, Si):
                corr = (v @ g @ v.T) @ (p.T @ t @ p)
                T.append(
                    sym(
                        sigma * mu * si
                        - v.T @ ((corr + corr.T) / (d[:, None] + d[None, :])) @ v
                    )
                )
            dx, dw, ds, dz = direction(T)
            ap, ad = limits(S, ds, Z, dz)
            ap *= 0.965
            ad *= 0.965
            x += ap * dx
            w += ad * dw
            S = [sym(s + ap * g) for s, g in zip(S, ds)]
            Z = [sym(z + ad * t) for z, t in zip(Z, dz)]
        raise RuntimeError("missing iterate")


# Recover exact coefficients in the real biquadratic field and write the witness.
def rad(m):
    return sum(
        1 << j for j, k in enumerate([6, 10]) if (m.count(k) + m.count(k + 1)) % 2
    )


radval = (1, 2, 3, 6)


def angle(m):
    return sum(1 - 2 * (i % 2) for i in m if i % 4 > 1) % 4


def column(m):
    v = defaultdict(int)
    for j, i in enumerate(m):
        k = -1 if i % 4 < 2 else 1
        u = 12 + int((i % 2 == 0) == (k < 0))
        a = tuple(sorted(m[:j] + (i ^ 2,) + m[j + 1 :])) + (u,)
        fac = math.gcd(radval[rad(m)], i // 4 + 1)
        for p, t in red(a):
            v[p] += t * fac * k
    return {k: t for k, t in v.items() if t}


def repair(rows, x):
    basis = {}
    for row in rows:
        t = {k: Fr(v) for k, v in row.items() if v}
        for i, u in basis.items():
            if i not in t:
                continue
            w = t[i]
            for j, y in u.items():
                t[j] = t.get(j, 0) - w * y
            t = {k: v for k, v in t.items() if v}
        if not t:
            continue
        i = min(t, key=lambda j: (abs(t[j]), j))
        basis[i] = {k: v / t[i] for k, v in t.items()}
    for i, t in reversed(list(basis.items())):
        x[i] = -sum((v * x[j] for j, v in t.items() if j != i), Fr(0))
    for row in rows:
        assert not sum(v * x[j] for j, v in row.items())
    return x


def storage(F, y, prec=48):
    D = 2**prec
    vals = [Fr(round(-a * D / sqrt(radval[rad(m)]))) for a, m in zip(y, F)]
    cols = [column(m) for m in F]
    rows = defaultdict(dict)
    for j, v in enumerate(cols):
        for m, t in v.items():
            if ff(m) == 1:
                rows[m][j] = t
    vals = repair(rows.values(), vals)
    L = lcm(*(v.denominator for v in vals))
    nums = [int(v * L) for v in vals]
    D *= L
    b = Fr(-2 * sum(u for m, u in zip(F, nums) if not ff(m)), D)
    terms = []
    right = defaultdict(int)
    for i, c in zip([2, 6, 10], [3, 3, 1]):
        right[(i, i + 1)] = D * c // 4
    for m, n, v in zip(F, nums, cols):
        if n:
            assert angle(m) == 0
            a = [0] * 8
            a[2 * rad(m)] = n
            for p in (m, star(m)):
                terms.append([list(p), n if not rad(m) else a])
        for p, w in v.items():
            right[p] -= n * w
    right = {p: n for p, n in right.items() if n}
    assert all(ff(p) > 1 for p in right)
    return dict(den=2 * D, terms=terms), b, right


def matrices(B, F):
    A, r, c, pos = build(B, F)
    M = -A[len(F) :].tocsr()
    d = np.concatenate(
        [(np.tril_indices(len(b))[0] != np.tril_indices(len(b))[1]) for b in B]
    )
    M.data *= np.where(d, sqrt(2.0), 1.0).repeat(np.diff(M.indptr))
    M.data = np.rint(M.data).astype(np.int64)
    return M, d, pos


def linearfit(M, d, pos, rhs, D, z):
    b = np.zeros(len(pos))
    for p, v in rhs.items():
        b[pos[p]] = float(v / D) * sqrt(radval[rad(p)])
    z = z / np.where(d, sqrt(2.0), 1.0)
    z = z.copy()
    err = b - M.T @ z
    act = M.getnnz(axis=0) > 0
    H = M.T.astype(float) @ M.astype(float)
    H = H + sp.diags((~act).astype(float))
    print("initial identities", max(abs(err)), flush=True)
    lu = sl.splu(H.tocsc())
    for _ in range(2):
        z += M @ lu.solve(b - M.T @ z)
    print("fit identities", max(abs(b - M.T @ z)), flush=True)
    return z


def exactfit(M, d, pos, rhs, D, z):
    # The matrix maps the lower triangular entries to coefficients in a real normal form.
    z0 = [round(float(t) * D) for t in z]

    p = M.indptr
    idx = M.indices
    coef = M.data
    a = np.diff(p)
    pivot = {int(idx[p[i]]): int(i) for i in np.where(a == 1)[0]}
    active = np.where(M.getnnz(axis=0) > 0)[0]
    extra = [int(i) for i in active if i not in pivot]
    print("indirect", len(extra), flush=True)
    E = M[:, extra].tocsc()
    rows = [
        {
            int(i): int(v)
            for i, v in zip(
                E.indices[E.indptr[k] : E.indptr[k + 1]],
                E.data[E.indptr[k] : E.indptr[k + 1]],
            )
        }
        for k in range(len(extra))
    ]
    residual = [[0] * 4 for _ in pos]
    for m, i in pos.items():
        residual[i][rad(m)] = rhs.get(m, 0)
    for j in range(len(z0)):
        v = z0[j]
        if not v:
            continue
        for k in range(p[j], p[j + 1]):
            residual[idx[k]][0] -= int(coef[k]) * v
    assigned = {}
    for r in range(4):
        rr = [dict(t) for t in rows]
        for t, i in zip(rr, extra):
            t[len(z0)] = -residual[i][r]
        if rr:
            # Solve supported off-diagonal entries before the single-term pivots.
            basis = {}
            for row in rr:
                t = {k: Fr(v) for k, v in row.items() if v}
                for i, u in basis.items():
                    if i not in t:
                        continue
                    w = t[i]
                    for j, y in u.items():
                        t[j] = t.get(j, 0) - w * y
                    t = {k: v for k, v in t.items() if v}
                if not t:
                    continue
                i = min(k for k in t if k != len(z0))
                basis[i] = {j: v / t[i] for j, v in t.items()}
            val = {len(z0): Fr(1)}
            for i, t in reversed(list(basis.items())):
                val[i] = -sum(
                    (v * val.get(j, 0) for j, v in t.items() if j != i), Fr(0)
                )
            val.pop(len(z0))
            for j, v in val.items():
                assigned.setdefault(j, [Fr(0)] * 4)[r] = v
                for k in range(p[j], p[j + 1]):
                    residual[idx[k]][r] -= int(coef[k]) * v
    for i, arr in enumerate(residual):
        if not any(arr):
            continue
        j = pivot[i]
        q = int(coef[p[j]])
        assigned[j] = [Fr(t, q) for t in arr]
    e = lcm(1, *(u.denominator for t in assigned.values() for u in t))
    z1 = [v * e for v in z0]
    zcheck = np.asarray(z0, float) / D
    for j, t in assigned.items():
        a = [0] * 8
        for r, v in enumerate(t):
            a[2 * r] = int(v * e)
        a[0] += z1[j]
        z1[j] = a if any(a[1:]) else a[0]
        zcheck[j] = math.fsum(
            a[2 * r] * sqrt(k) / (D * e) for r, k in enumerate(radval)
        )
    print(
        "field corrections",
        len(assigned),
        "den",
        D * e,
        "max perturbation",
        max(abs(zcheck - z)),
        flush=True,
    )
    return z1, D * e, zcheck


def writeout(B, z1, D, zz, Fpoly, b, filename, delta=0.0):
    grams = []
    i = 0
    lmin = math.inf
    for block in B:
        n = len(block)
        ij = np.tril_indices(n)
        k = n * (n + 1) // 2
        mat = np.empty((n, n))
        mat[ij] = zz[i : i + k]
        mat.T[ij] = zz[i : i + k]
        mi = np.linalg.eigvalsh(mat)[0]
        lmin = min(mi, lmin)
        if mi <= 0:
            raise ValueError((len(grams), n, mi))
        L = np.linalg.cholesky(mat - np.eye(n) * mi * 0.5)
        LG = 2**55
        fac = [[round(float(t) * LG) for t in row[: j + 1]] for j, row in enumerate(L)]
        lo = [z1[i + j * (j + 1) // 2 : i + (j + 1) * (j + 2) // 2] for j in range(n)]
        grams.append(
            {
                "basis": [[list(m), angle(m)] for m in block],
                "den": D,
                "lower": lo,
                "factor": {"den": LG, "lower": fac},
            }
        )
        i += k
    assert i == len(zz)
    sub = {
        "kind": "exposure_certificate",
        "denominator": lcm(D, Fpoly["den"], b.denominator, 8),
        "bound": [b.numerator, b.denominator],
        "knots": [[0, 1], [4, 1]],
        "interfaces": [],
        "cells": [
            {"storage": Fpoly, "drift": [{"guard": 0, "grams": grams}], "terminal": []}
        ],
    }
    data = (json.dumps(sub, separators=(",", ":")) + "\n").encode()
    print(
        "minimum eigenvalue",
        lmin,
        "bound",
        float(b),
        b,
        "bytes",
        len(data),
        "sha256",
        hashlib.sha256(data).hexdigest(),
        flush=True,
    )
    os.makedirs(filename, exist_ok=True)
    open(filename + "/certificate.json", "wb").write(data)


def recover(B, F, y, folder, eps=1e-7, prec=48):
    st, b, rhs = storage(F, y, prec)
    print("objective", float(b), "den", st["den"], flush=True)
    M, d, pos = matrices(B, F)
    z = y[len(F) :].copy()
    z[~d] += eps
    z = linearfit(M, d, pos, rhs, st["den"], z)
    z1, D, zz = exactfit(M, d, pos, rhs, st["den"], z)
    writeout(B, z1, D, zz, st, b, folder)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    B = makeB(2)
    F = get(B)
    s = SDP(B, F)
    s.c -= 1e-7 * s.mt @ s.pack([np.eye(n) for n in s.b])
    y = s.run()
    recover(B, F, y, "reconstructed")
