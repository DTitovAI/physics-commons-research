"""Check a full three-by-three open dimer square, with both planar directions present."""

import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from verify_ribbons import gram_prover, spin_matrix_for


def square():
    sites = list(product(range(3), repeat=2))
    terms = [(None, (i,)) for i in range(9)]
    for i, (x, y) in enumerate(sites):
        horizontal = (x+y) % 2 == 0
        for s in (-1, 1):
            p = (x+s, y) if horizontal else (x, y+s)
            if p in sites:
                terms.append((None, (i, sites.index(p), int(s > 0))))
    assert len(terms) == 21
    # The opposite phase is obtained by transposing the square, with tips
    # labelled by the sign of the incoming arrow along its axis.
    return sites, terms


def reflect_basis(basis, sites, axis):
    image = np.zeros_like(basis)
    for i, (x, y) in enumerate(sites):
        p = (2-x, y) if axis == 0 else (x, 2-y)
        # The two tips swap iff this reflection reverses the axis of incoming bonds.
        incoming_horizontal = (x+y) % 2 == 1
        swap = int(incoming_horizontal == (axis == 0))
        for tip in (0, 1):
            old, new = 2*i + tip, 2*sites.index(p) + (tip ^ swap)
            image |= ((basis >> old) & 1) << new
    loc = np.searchsorted(basis, image)
    assert np.array_equal(basis[loc], image)
    return loc


def check(scratch):
    gram = gram_prover()
    sites, terms = square()
    matrix, basis = spin_matrix_for(9, terms, [81]*9 + [63]*12, 100)
    n = len(basis)
    ix = np.arange(n)
    gens = [np.searchsorted(basis, ((1 << 18)-1) ^ basis),
            reflect_basis(basis, sites, 0), reflect_basis(basis, sites, 1)]
    for g in gens:
        assert np.array_equal(g[g], ix) and (matrix[g, :][:, g] - matrix).nnz == 0
        for h in gens:
            assert np.array_equal(g[h], h[g])
    group = list(product(range(2), repeat=3))
    perms = []
    for word in group:
        p = ix
        for active, g in zip(word, gens):
            if active:
                p = g[p]
        perms.append(p)
    perms = np.array(perms)
    reps = ix[np.min(perms, axis=0) == ix]
    rows = []
    for char in group:
        signs = 1 - 2*(np.asarray(group) @ char % 2)
        keep = np.all((perms[:, reps] != reps) | (signs[:, None] == 1), axis=0)
        r = reps[keep]
        U = sparse.csr_matrix((np.repeat(signs, len(r)),
                              (perms[:, r].ravel(), np.tile(np.arange(len(r)), 8))),
                              shape=(n, len(r)), dtype=np.int64)
        local = (U.T @ matrix @ U).tocsr()
        local.eliminate_zeros()
        assert (local - local.T).nnz == 0
        with TemporaryDirectory(dir=scratch) as tmp:
            result = gram(local, tmp, tile=256, bits=29, shift_bits=18)
        assert result["min_integer_margin"] > 0
        rows.append(dict(character=char, dimension=len(r), grid=result["grid"],
                         integer_margin=result["min_integer_margin"]))
    assert sum(r["dimension"] for r in rows) == n == 48620
    return dict(onsite="81/100", bonds=12, gap=str(1-F(81,100)-3*F(9,100)/2), exact_blocks=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path, default=None)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(check(args.scratch), indent=2))
