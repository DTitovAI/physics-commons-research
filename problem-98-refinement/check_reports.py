"""Check saved arithmetic, identities of inputs and coverage. No matrix factor is recomputed here."""

from patch import R, jsonload, sha256, paths, F
from six import checks


def check(name, coeff, tags, dimensions):
    a = jsonload(R / name)
    assert a["inputs"] == [sha256(p.read_bytes()).hexdigest() for p in paths]
    assert a["coefficients"] == jsonload(R / coeff)
    assert (
        sum(a["coefficients"]["numerators"])
        == a["coefficients"]["denominator"]
        == 10000
    )
    assert [b["tag"] for b in a["checks"]] == tags
    assert [b["order"] for b in a["checks"]] == dimensions
    for b in a["checks"]:
        assert b["denominator"] % b["quotient"] == 0
        assert len(b["sha256"]) == len(b["lower_hash"]) == len(b["states"]) == 64
        assert sum(x.get("order", x.get("n")) for x in b["proofs"]) == b["order"]
        for z in b["proofs"]:
            if "min_integer_margin" in z:
                assert (
                    z["positive_definite"]
                    and z["positivity_recomputed"]
                    and z["min_integer_margin"] > 0
                )
            else:
                assert z["method"] == "integer_gram" and z["margin"] > 0
    print(name, "positive blocks", sum(len(b["proofs"]) for b in a["checks"]))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(
        "patch.json",
        "coeff.json",
        ["L", "H", "12345678", "12345679"],
        [6434, 125, 24309, 24309],
    )
    check("six-checks.json", "six.json", checks, [50193, 17875, 24309, 24309, 125])
    b = jsonload(R / "obstruction.json")
    x, y = [b[k] for k in ("01234678A", "12345689A")]
    a, c = F(x["intercept"]), F(y["intercept"])
    u, v = F(x["slope"]), F(y["slope"])
    assert u > 0 > v and -a / u == F(x["threshold"]) > 0 > F(y["threshold"]) == -c / v
    p = F(b["first_probability"])
    assert (
        0 < p < 1
        and p * u + (1 - p) * v == 0
        and p * a + (1 - p) * c == F(b["invariant_energy"]) < 0
    )
    for z in (x, y):
        f = jsonload(R / z["path"])
        assert len(f["vector"]) == 92377 and F(
            f.get("energy", f.get("intercept"))
        ) == F(z["intercept"])
    print(
        "Incompatible necessary transfer coefficients verified from the archived rational forms"
    )


if __name__ == "__main__":
    main()
