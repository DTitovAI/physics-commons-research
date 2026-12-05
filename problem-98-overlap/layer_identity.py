"""Reconstruct a simple fragment and check its averaged physical-spin Hamiltonian."""
from fractions import Fraction
from itertools import product

from certificate import add, dot, group, norm_word, quantize, translated
from mixed_cells import endpoints
from quadratic import expanded_atoms
from verify_mixed import check_periodic_support


def verify_simple_parent(record, coupling, interlayer):
    assert all(op[0] in ("q", "p", "v") for op in record["operators"])
    if interlayer == 0:
        assert all(point[2] == 0 for point in (*record["points"], *record["extra"]))
    parent = {}
    atoms = expanded_atoms(record["points"], record["extra"], record["operators"])
    for weight, atom in zip(quantize(record, coupling), atoms, strict=True):
        for word, value in atom.items():
            add(parent, word, weight * value)

    average = {}
    footprints = []
    for symmetry in group():
        image = translated(parent, symmetry)
        footprints.append({"matrix": [(1, word) for word, value in image if value]})
        for word, value in image:
            add(average, norm_word(word), Fraction(4, len(group())) * value)

    expected = {(): Fraction(3)}
    for x, y, z in product(range(2), repeat=3):
        site = (x, y, z)
        for neighbor in ((x + 1, y, z), (x, y + 1, z)):
            for word, value in dot((site,), (neighbor,)).items():
                add(expected, norm_word(word), coupling * value)
        if x == y:
            u, v = (x-y)//2, (x+y)//2
            a, b = endpoints((u, v, z))
            for word, value in dot((a,), (b,)).items():
                add(expected, norm_word(word), value)
            if interlayer:
                upper = endpoints((u, v, z+1))
                for word, value in dot((a,b), upper).items():
                    add(expected, norm_word(word), interlayer * value)
    assert expected == average
    return check_periodic_support({"terms": footprints})
