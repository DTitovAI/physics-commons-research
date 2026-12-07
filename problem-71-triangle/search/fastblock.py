import numpy as np, proj as p, m2
from scipy import sparse as sp


def build():
    p.init()
    D = m2.get()
    gs, Q, cs = np.load("repr.npz").values()
    # rows of D modulo sym group can be precompressed
    canon = np.minimum.reduce(
        [
            np.minimum(g[:, None], g[None, :]) * 1024
            + np.maximum(g[:, None], g[None, :])
            for g in gs[:1]
        ]
    )
    for g in gs[1:]:
        canon = np.minimum(
            canon,
            np.minimum(g[:, None], g[None, :]) * 1024
            + np.maximum(g[:, None], g[None, :]),
        )
    codes, ix = np.unique(canon, return_inverse=True)
    ix = ix.ravel()
    print(len(codes), flush=True)
    Y = D.reshape(-1, 16)[codes]
    T = sp.csr_matrix(
        ((0.25 / np.sqrt(p.m[Y])).ravel(), Y.ravel(), np.arange(len(Y) + 1) * 16),
        shape=(len(Y), p.n),
    )
    out = []
    sizes = []
    for u in np.unique(cs):
        H = sp.csr_matrix(Q[:, cs == u].T)
        L = sp.kron(H, H, format="csr")
        S = sp.csr_matrix(
            (L.data, ix[L.indices], L.indptr), shape=(L.shape[0], len(codes))
        )
        S.sum_duplicates()
        S.eliminate_zeros()
        out.append(S)
        sizes.append(H.shape[0])
    B = sp.vstack(out, format="csr")
    print("200", B.shape, B.nnz, flush=True)
    sp.save_npz("m200.npz", B)
    np.save("sizes.npy", np.array(sizes))
    sp.save_npz("T200.npz", T)


if __name__ == "__main__":
    build()
