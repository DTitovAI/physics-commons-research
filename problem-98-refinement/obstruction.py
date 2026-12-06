"""No single real coefficient of the chosen triple transfer works for the six-test trial."""

from adjust import *


def derive(cache=None):
    if not __debug__:
        raise RuntimeError("enable assertions")
    if cache is None:
        enable()
        combined = merge()
    result = {}
    values = []
    for tag, f in [
        (TAG, "shift-01234678A-1_250.gz"),
        ("12345689A", "failure-12345689A.gz"),
    ]:
        if cache is None:
            M, d, w, st = assemble(combined, tag)
        else:
            M, d, w, st = load(cache, tag)
        ref = jsonload(R / f)
        assert tag == ref["tag"] and hash_matrix(M, d) == ref["sha256"]
        assert len(ref["vector"]) == len(w) == 92377
        assert all(type(x) == int and abs(x) <= 4096 for x in ref["vector"])
        v = np.array(ref["vector"], dtype=np.int64)
        a, b = assess(M, d, w, st, tag, v)
        assert a == F(ref.get("energy", ref.get("intercept"))) < 0
        if "slope" in ref:
            assert b == F(ref["slope"])
        values.append((a, b))
        result[tag] = dict(
            path=f, intercept=str(a), slope=str(b), threshold=str(-a / b)
        )
    (a, b), (c, d) = values
    assert b > 0 > d and -a / b > 0 > -c / d
    p = -d / (b - d)
    assert 0 < p < 1 and p * b + (1 - p) * d == 0
    value = p * a + (1 - p) * c
    assert value < 0
    result.update(first_probability=str(p), invariant_energy=str(value))
    print("mixture expectation independent of the transfer", float(value), flush=True)
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        jwrite(R / "obstruction.json", derive(Path(sys.argv[1])))
    else:
        assert derive() == jsonload(R / "obstruction.json")
