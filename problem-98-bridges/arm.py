"""Mixed layer test containing two inequivalent vertical square locations."""

from mixed_test import *
from enhanced_seam import complete

SECOND = [1, 2, 3, 4, 5, 6, 7, 8]


def projected(kept, cache):
    paths = [
        PREV / "unrestricted.json",
        PREV / "target-energy.json",
        PRE / "bulk.json",
        HERE / "bulk" / "bulk.json",
        HERE / "energy" / "bulk.json",
        HERE / "nine" / "bulk.json",
        ROOT / "bulk" / "bulk.json",
        ROOT / "walls" / "bulk.json",
    ]
    g = complete(kept, cache, paths)
    assert not g[2].any() and set(kept).isdisjoint({0, 10})
    return g


if __name__ == "__main__":
    t = Path(sys.argv[1])
    g = projected(SECOND, t / "second.pkl")
    ms = normalized(g[0], g[1])
    for x in [
        np.eye(8)[7],
        np.array(load_json(t / "pass0.json")["coeff"][:8]) / 1.0e5,
        np.eye(8)[6],
    ]:
        v, U = eigsh(sum(c * A for c, A in zip(x, ms)), k=1, which="SA", tol=1.0e-6)
        print("second", x[-2:], v, flush=True)
