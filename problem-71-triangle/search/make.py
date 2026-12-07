import numpy as np
import proj as p

p.init()


def factor(A):
    e, V = np.linalg.eigh(-A)
    return V[:, e > 1e-9] * np.sqrt(e[e > 1e-9])


def getfac(path):
    data = np.load(path)
    U, V = data["u"], data["v"]
    adj = data["ad"] if "ad" in data else np.ones(1024)
    r = data["ratio"] if "ratio" in data else np.ones(p.n)
    mats = []
    for j, M in enumerate(U):
        div = r[p.d[j]]
        dx = np.sqrt(np.diag(div))
        assert np.allclose(div, np.outer(dx, dx))
        mats.append((p.k[j] ** 0.25 / dx[:, None]) * factor(M))
    R = np.load("repr.npz")
    Q, cs = R["Q"], R["cs"]
    cols = []
    start = 0
    for h, c in zip(np.load("sizes.npy"), np.unique(cs)):
        cols.append(Q[:, cs == c] @ factor(V[start : start + h * h].reshape(h, h)))
        start += h * h
    L = np.hstack(cols) * adj[:, None] * 0.5
    return mats, L


def projh(ms, L):
    D1 = np.bincount(
        p.d.ravel(), weights=np.stack([m @ m.T for m in ms]).ravel(), minlength=p.n
    )
    import m2

    D2 = np.zeros(p.n)
    M = (L @ L.T).ravel()
    d = m2.get().reshape(-1, 16)
    for i in range(16):
        D2 += np.bincount(d[:, i], weights=M, minlength=p.n)
    return (D1 + D2) / p.m
