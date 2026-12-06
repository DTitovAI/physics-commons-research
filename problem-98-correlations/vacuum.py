"""Independently check each parent's action on its dimer singlets, with arbitrary free spins.

On a singlet, (A tensor sigma_b)|s> = -(A sigma_b tensor I)|s>.
Keep the real/imaginary phase separately and accumulate only rational numbers.
The check of each marked exchange is part of overlap_verify.occupations.
"""

from collections import defaultdict
from results import CASES, HERE, F, read
from verify import quantize, expanded_atoms, endpoints


def test_parent(rec, g):
    assert F(rec["rational_certificate"]["g"]) == g
    pairs = [endpoints(pt) for pt in rec["points"]]
    single = list(map(tuple, rec["extra"]))
    assert len({q for p in pairs for q in p} | set(single)) == 2 * len(pairs) + len(
        single
    )
    poly = defaultdict(F)
    atoms = expanded_atoms(rec["points"], rec["extra"], rec["operators"])
    for weight, words in zip(quantize(rec, g), atoms, strict=True):
        for term, c in words.items():
            poly[term] += weight * c
    total = defaultdict(F)
    for word, c in poly.items():
        operators = {w[:3]: w[3] for w in word}
        assert len(operators) == len(word)
        vector = []
        phase = 0
        for u, v in pairs:
            a = operators.pop(u, "")
            b = operators.pop(v, "")
            if b:
                phase += 2
                if not a:
                    a = b
                elif a == b:
                    a = ""
                else:
                    phase += 1 if (a + b) in ("XY", "YZ", "ZX") else -1
                    a = ({"X", "Y", "Z"} - {a, b}).pop()
            vector.append(a)
        vector.extend(operators.pop(z, "") for z in single)
        assert not operators
        total[tuple(vector), phase % 2] += -c if phase % 4 >= 2 else c
    assert not any(total.values())
    return len(poly)


def check(name):
    spec = read(HERE / name / "bulk.json")
    count = test_parent(read(HERE / name / spec["parent"]), F(spec["coupling"]))
    print(
        name, "singlet columns vanish, parent Pauli terms examined", count, flush=True
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for name in CASES:
        check(name)
