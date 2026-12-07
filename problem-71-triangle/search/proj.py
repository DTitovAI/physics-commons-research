import numpy as np, os, itertools
from scipy.linalg import qr


def init():
    global I, x, m, n, c, k, d, F, G, cn
    data = np.fromfile("orb", np.int32)
    I = data[: 1 << 24]
    x, m = np.split(data[len(I) :], 2)
    n = len(x)
    assert m.sum() == len(I)
    # c equivalence
    cn = np.zeros(256, dtype=int)
    for i in range(256):
        if cn[i]:
            continue
        a = np.array([(i >> 2 * j) & 3 for j in range(4)]).reshape(2, 2)
        for p in itertools.permutations(range(4)):
            b = np.array(p)[a]
            for B in [b, b.T]:
                for H in [B, B[::-1]]:
                    for J in [H, H[:, ::-1]]:
                        cn[J.ravel() @ [1, 4, 16, 64]] = i + 1
    c, k = np.unique(cn - 1, return_counts=True)
    d = I.reshape(256, 256, 256)[c].copy()
    assert np.all(np.bincount(d.ravel(), np.repeat(k, 65536)) == m)
    F = np.sqrt(k[:, None, None] / m[d])
    G = F**2


def probs(p):
    # pair correlation =1/4, triple=1/2. Exactly two equal: sums 1,-2 ; all distinct: -3,2
    u = 1 - p
    return np.array(
        [
            (1 + 9 * u * u / 4 + 3 * u**3) / 64,
            (1 + u * u / 4 - u**3) / 64,
            (1 - 3 * u * u / 4 + u**3) / 64,
        ]
    )


def buildr():
    Ts = []
    for ids in [[0, 2, 8, 5, 7, 11], [0, 5, 6, 7, 9, 11]]:
        # A00 reads beta0,gamma0; remaining B10 B11 C01 C11
        X = np.arange(4096)
        mat = (X[:, None] >> 2 * np.arange(6)) & 3
        can = np.array(
            [
                sum(
                    4**i * dict(zip(dict.fromkeys(y), range(4)))[v]
                    for i, v in enumerate(y)
                )
                for y in mat
            ]
        )
        w, ix = np.unique(can, return_inverse=True)
        ix = ix.ravel()
        idx = (
            I.reshape([4] * 12, order="F")
            .transpose(ids + [j for j in range(12) if j not in ids])
            .reshape(4096, 4096, order="F")
        )
        M = np.zeros((len(w), n), dtype=np.int32)
        for j in range(4096):
            M[ix[j]] += np.bincount(idx[j], minlength=n).astype(np.int32)
        Ts.extend([M, w, ix, np.bincount(ix)])
    np.savez("eqs.npz", *Ts)


def ae(p):
    if not os.path.exists("eqs.npz"):
        buildr()
    ts = list(np.load("eqs.npz").values())
    Am = []
    for M, w, ix, b in (ts[:4], ts[4:]):
        T = M / b[:, None]
        if np.array_equal(ts[1], w) and not Am:
            prob = probs(p)[
                [len(set((i % 4, i // 4 % 4, i // 16))) - 1 for i in range(64)]
            ]
            # unconditional product
            S = prob[w % 64] * prob[w // 64]
            Am.append(T - S[:, None] * m)
        else:
            Am.append(T - T[ix[(w // 4 * 4)[:, None] + np.arange(4)]].mean(1))
    return np.vstack(Am)


def affine(p, sc):
    A = ae(p)
    A = A * sc
    A /= np.maximum(np.linalg.norm(A, axis=1, keepdims=True), 1e-15)
    # Column space via pivoted QR
    q, r, perm = qr(A.T, mode="economic", pivoting=True)
    q = q[:, : np.sum(abs(np.diag(r)) > 1e-9)].copy(order="F")
    h = m * sc
    a = h - q @ (q.T @ h)
    a /= np.linalg.norm(a)
    return np.column_stack([q, a]), a / (a @ h) * len(I)


def ad(u):
    return np.bincount(d.ravel(), weights=(F * u).ravel(), minlength=n)
