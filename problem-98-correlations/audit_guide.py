"""Re-examine a numerical proposal using a restarted eigensolver in each entire sector."""

from stress import *
import examine


def reconstruct(stem, snap, seed=None, ref=None):
    d = jsonload(snap)
    if d.get("stationarity"):
        gr, h = ref if ref else (d["reference_g"], d["reference_h"])
        m, x = station(stem, snap, seed, gr, h, d["stationary_scale"])
        for bl in m.bl:
            bl.aux[1].coeff = m.ncoeff(x)
    elif "products" in d:
        m = make(
            stem,
            d["parents"][0],
            d["products"],
            d["order"],
            d["center"],
            seed=seed,
            h=d["h"],
            vertical=d.get("search") == "vertical",
            qscale=d["qscale"],
        )
        x = np.array(d["vector"])
    else:
        m, raw = examine.load(stem, d, seed)
        assert not raw
        if d.get("search") == "vertical":
            verticalize(m)
        x = np.array(d["vector"])
    if "products" in d:
        for bl in m.bl:
            bl.aux[0].coeff = m.qcoeff(x)
    assert d["base"] == m.base and len(x) == m.num + 1
    return m, x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stem", type=Path)
    ap.add_argument("snap", type=Path)
    ap.add_argument("--seed", type=Path)
    a = ap.parse_args()
    m, x = reconstruct(a.stem, a.snap, a.seed)
    print("trial", m.base + x[0])
    d = examine.examine(m, x)
    jwrite(a.snap.with_suffix(".eigs"), d)
