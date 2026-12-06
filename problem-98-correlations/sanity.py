"""Small negative controls for the physical identity and the compact certificate format."""

from copy import deepcopy
from fractions import Fraction as F
from results import HERE, read, audit
from verify import explicit_physical
from overlap_verify import occupations


def expect_failure(label, fn):
    try:
        fn()
    except AssertionError:
        print("Correctly rejected", label)
        return
    raise RuntimeError("Corrupted example passed: " + label)


def run():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    path = HERE / "damped"
    s = read(path / "bulk.json")
    parent = read(path / s["parent"])
    g, h, r = map(F, (s["coupling"], s["interlayer"], s["damping"]))
    explicit_physical(parent, g, h, r)
    expect_failure(
        "wrong damping", lambda: explicit_physical(parent, g, h, r + F(1, 1000000))
    )
    expect_failure(
        "wrong vertical exchange",
        lambda: explicit_physical(parent, g, h + F(1, 1000000), r),
    )
    rows = deepcopy(s["terms"])
    groups = tuple(tuple(tuple(v) for v in span) for span in s["groups"])
    bonds = tuple(
        tuple(tuple(tuple(v) for v in span) for span in edge) for edge in s["bonds"]
    )
    f = len(parent["points"])

    def check_terms():
        occupations(groups, f, bonds, rows[:4], s["denominator"])

    check_terms()
    rows[0][-2:] = [0, 0]
    expect_failure("unmarked identity as the second orbit mate", check_terms)
    d = read(path / "proof.json")
    audit("damped", path, d)
    d["blocks"].pop()
    expect_failure("missing signed block", lambda: audit("damped", path, d))
    d = read(path / "proof.json")
    t = d["blocks"][-1]["proofs"][0]
    t["min_integer_margin"] = 0
    expect_failure("nonpositive recorded margin", lambda: audit("damped", path, d))


if __name__ == "__main__":
    run()
