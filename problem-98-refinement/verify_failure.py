"""Replay the wider projection and measure which coherences affect this one local direction."""

from merged import *
from scipy.sparse import save_npz


def analyze(M, d, w, st, ref):
    tag = ref["tag"]
    assert tag == "01234678A" and len(w) == 92377
    assert hash_matrix(M, d) == ref["sha256"]
    assert len(ref["vector"]) == len(w) and all(
        type(x) == int and abs(x) <= 4096 for x in ref["vector"]
    )
    v = np.array(ref["vector"], dtype=np.int64)
    norm = sum(int(x) ** 2 * int(y) for x, y in zip(v, w, strict=True))
    f = lambda u: F(quad(M, u), d * norm)
    base = f(v)
    assert F(ref["energy"]) == base < 0
    print("rational energy", base, flush=True)
    data = {}
    for j, c in enumerate(tag):
        k = int(c, 16)
        hit = (st >> (2 * j) & 3) != 0
        # Projecting out the cross terms between the singlet and triplet for a single dimer.
        q = f(v * hit)
        e = f(v * (~hit))
        data[k] = dict(
            singlet=str(e), triplet=str(q), cross=str(base - e - q), dephased=str(e + q)
        )
        print(
            k,
            round(float(e), 8),
            round(float(q), 8),
            round(float(e + q), 8),
            flush=True,
        )
    return dict(
        energy=str(base),
        tag=tag,
        dimension=len(w),
        sha256=ref["sha256"],
        norm=norm,
        contributions=data,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    enable()
    x = merge()
    tag = "01234678A"
    M, d, w, st = assemble(x, tag)
    if len(sys.argv) > 1:
        t = Path(sys.argv[1])
        save_npz(t / "allarms.npz", M, compressed=False)
        np.savez(t / "allmeta.npz", st=st, w=w, d=d)
    info = analyze(M, d, w, st, jsonload(R / ("failure-" + tag + ".gz")))
    if len(sys.argv) > 1:
        jwrite(R / "diagnostic.json", info)
    else:
        assert json.loads(json.dumps(info)) == jsonload(R / "diagnostic.json")
