"""Numerical diagnostic on both marked and unmarked principal submatrices."""

from faces import *
from scipy.sparse.linalg import eigsh


def test(root, name):
    guide = jsonload(name)
    m, x = setup_target(root, name, guide["masks"], guide["charge"])
    mm = guide["masks"][0]
    cs = [sc.sub_sums(M, "down") for M in m.weights(x)]
    print("guide", x[0], guide["iteration"], flush=True)
    for bl in sorted(m.bl, key=lambda b: b.n):
        A = bl.matrix(0.0, cs[0])
        yes = (bl.pat & mm) == mm
        assert np.max(abs((A - A.T).data), initial=0) < 1e-8
        cuts = [A]
        if yes.any():
            v = A[yes][:, yes] - sparse.diags(guide["charge"] * bl.scale[yes])
            cuts += [v, A[~yes][:, ~yes]]

        def low(m):
            w = eigsh(
                m,
                k=1,
                which="SA",
                tol=1e-5,
                ncv=40,
                v0=bl.rng.normal(size=m.shape[0]),
                maxiter=3000,
                return_eigenvectors=False,
            )
            return float(w[0])

        print(bl.tag, bl.n, *[round(low(t), 8) for t in cuts], flush=True)


if __name__ == "__main__":
    test(Path(sys.argv[1]), Path(sys.argv[2]))
