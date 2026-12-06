"""Cold-start independent eigensolver, preflight only. No signs certified here."""

from motifs import *
from types import SimpleNamespace
from coordinates import coordinates
import engine


def test(stem, snap, check, bname):
    d = jsonload(snap)
    engine.init(stem)
    m, x = coordinates(stem, d)
    c = sc.sub_sums(m.weights(x)[0], "down")
    q = m.qcoeff(x)
    z = (
        optional_raw(stem / "cache")
        if bname == "cache"
        else jsonload(stem / bname / "seed.gz")
    )
    if bname == "cache":
        z = jsonload(C / "bulk" / "seed.json.gz")
    s = np.array(z["vector"])[0]
    folder = stem / bname
    vals = {}
    f = sum(len(p) == 2 for p in z["groups"])
    for mask in [0, 1, 2, 4, 3, 5, 6, 7]:
        if not (folder / f"{mask}.pkl").exists():
            continue
        with (folder / f"{mask}.pkl").open("rb") as a:
            packs = pickle.load(a)
        for i, p in enumerate(packs):
            bl = engine.Block(p, 1310 + 2 * mask + i)
            bl.base += s * bl.slope
            if d.get("products"):
                assert (folder / f"prod-{d['products']}-{bl.tag}.bin").exists()
                register(bl, folder, d["products"], m.orbs, None, f)
                bl.aux[0].coeff = q
            if "mode" in d:
                u = sum(
                    (bl.pat & mask0 == mask0).astype(float) for mask0 in d["masks"]
                ) / len(d["masks"])
                bl.base[bl.di] += d["charge"] * bl.scale * u
                v = d["goal"] - d["base"]
                floor = 0.0
            else:
                v = x[0]
                floor = d["base"] + v
            a = bl.matrix(v, c)
            assert abs((a - a.T).data).max(initial=0) < 1e-9

            def mv(w):
                y = np.empty(len(w))
                engine.lib.step(bl.n, *fargs(a.data, a.indices, a.indptr, w, y))
                return y - 0.08 * w

            b = engine.LinearOperator(a.shape, matvec=mv, dtype=float)
            start = now()
            val, vec = eigsh(
                b,
                k=1,
                which="SA",
                tol=1.0e-6,
                ncv=64,
                maxiter=5000,
                v0=bl.rng.normal(size=bl.n),
            )
            e = val[0] + 0.08
            res = np.linalg.norm(a @ vec[:, 0] - e * vec[:, 0])
            print(
                bl.tag,
                bl.n,
                "estimated minimum",
                e,
                "residual",
                res,
                "s",
                round(now() - start, 2),
                flush=True,
            )
            vals[bl.tag] = [float(e), float(res)]
            jwrite(
                check,
                dict(
                    at=floor,
                    estimates=vals,
                    minimum=min(w[0] for w in vals.values()),
                    positivity_verified=False,
                ),
            )
            del a, bl
        del packs


if __name__ == "__main__":
    test(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), "cache")
