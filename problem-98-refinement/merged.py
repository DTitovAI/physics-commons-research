"""Sum the eleven redistributions before constructing either sparse orientation."""

from patch import *
from negative import quad
from projection import physical_poly, add, project
import projection
from collections import defaultdict
from math import gcd
from exact import ov
import engine
from engine import fargs


def merge():
    c = jsonload(R / "six.json")
    g = c["denominator"]
    ks = c["numerators"]
    assert sum(ks) == g and g > 0
    spec = load_json(paths[0])
    patch = Patch(spec)
    pol = {}
    other = defaultdict(int)
    for p, k in zip(paths, ks, strict=True):
        spec_i = load_json(p)
        assert all(
            spec_i[key] == spec[key] for key in ["groups", "bonds", "denominator"]
        )
        parent = target_parent(p, spec_i)
        f = physical_poly(parent, TARGET)
        # Positions 4 and 7 map to the two common passive dimers 5 and 9.
        for i in (4, 7):
            dimer = patch.original[i]
            assert all(
                mapped(dimer, t) == patch.pairs[5 if i == 4 else 9]
                for t in patch.orientations
            )
            assert all(
                len(a) == 2 or tuple(a[0]) not in dimer
                for bond in spec_i["bonds"]
                for a in bond
            )
            swap = dict(zip(dimer, dimer[::-1]))
            assert all(
                f.get(tuple(sorted((*swap.get(w[:3], w[:3]), w[3]) for w in word)), 0)
                == val
                for word, val in f.items()
            )
        for word, val in f.items():
            add(pol, word, k * val / g)
        for z, *key in spec_i["terms"]:
            other[tuple(key)] += k * z
        print("combined", p.parent.name, p.name, len(pol), flush=True)
    spec["terms"] = [[n, *k] for k, n in other.items() if n]
    spec["denominator"] *= g
    assert sum(abs(x[0]) for x in spec["terms"]) < 2**52
    return spec, patch, pol


def assemble(data, tag):
    spec, patch, pol = data
    keep = [int(c, 16) for c in tag]
    assert keep == sorted(set(keep))
    old = projection.physical_poly
    try:
        projection.physical_poly = lambda rec, g: pol
        factors = []
        for sym in patch.orientations:
            st, a, d, w = projected_matrix(spec, None, TARGET, patch, sym, keep)
            if not factors:
                weights, states = w, st
            assert np.array_equal(states, st) and np.array_equal(weights, w)
            factors.append((a, d))
            print("orientation", tag, len(w), a.nnz, d, flush=True)
    finally:
        projection.physical_poly = old
    den = lcm(*(int(d) for a, d in factors))
    assert (
        sum(int(abs(a.data).max(initial=0)) * (den // int(d)) for a, d in factors)
        < 2**60
    )
    m = sum(a * (den // int(d)) for a, d in factors).tocsr()
    m.eliminate_zeros()
    m.sort_indices()
    return m, 2 * den, w, states


def search(M, d, w, tag, t):
    W = sparse.diags(w ** (-0.5))
    A = (W @ M.astype(float) @ W / d).tocsr()

    def op(y):
        y = np.ascontiguousarray(y)
        v = np.empty_like(y)
        engine.lib.step(len(y), *fargs(A.data, A.indices, A.indptr, y, v))
        return v - 0.09 * y

    e, v = eigsh(
        LinearOperator(A.shape, matvec=op, dtype=float),
        which="SA",
        k=1,
        ncv=36,
        tol=1e-6,
        v0=np.random.default_rng(880).normal(size=len(w)),
    )
    a = v[:, 0] / np.sqrt(w)
    u = np.rint(a * 4096 / max(abs(a))).astype(np.int64)
    y = F(quad(M, u), d * sum(int(i) ** 2 * int(j) for i, j in zip(u, w, strict=True)))
    print("trial", tag, len(w), float(e[0] + 0.09), float(y), flush=True)
    if y < 0:
        jwrite(
            R / ("failure-" + tag + ".gz"),
            dict(tag=tag, vector=u.tolist(), sha256=hash_matrix(M, d), energy=str(y)),
        )
    return y


def run(t, o, tags):
    enable()
    engine.init(t)
    data = merge()
    for tag in tags:
        M, d, w, st = assemble(data, tag)
        if tag in ("12345678", "1234689A", "12345679"):
            old, b, sw, meta = matrix(tag, t, o, "six.json")
            assert (
                np.array_equal(sw, w)
                and sha256(st.astype(">i8").tobytes()).hexdigest() == meta["states"]
            )
            g = gcd(b, d)
            assert (
                max(abs(int(M.data.max())), abs(int(M.data.min()))) * (b // g)
                + int(abs(old.data).max()) * (d // g)
            ) < 2**62
            assert not (M * (b // g) - old * (d // g)).nnz
            print("matched independently assembled terms", tag, flush=True)
        y = search(M, d, w, tag, t)
        if y < 0:
            return


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:])
