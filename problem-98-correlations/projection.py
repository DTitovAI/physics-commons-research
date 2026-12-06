"""Two reflected 20-spin overlap fragments, optionally compressed on fixed singlets."""

from fractions import Fraction as F
from math import lcm

import numpy as np
from scipy import sparse

from pencil import PREV  # Locate the previously published proof modules.
from overlap_verify import (
    enable,
    load_json,
    physical_record,
    occupations,
    quantize,
    expanded_atoms,
    add,
    dot,
    transform,
    group,
    LocalPencil,
)
from fusion import IDENTITY, mate

MIRROR = (1, -1, -1, 1, 1, 1, 0)
TARGET = F(63, 100)


def mapped(g, sym):
    return tuple(sorted(transform(p, sym) for p in g))


class Patch:
    def __init__(self, spec, sym=MIRROR):
        self.orientations = (IDENTITY, sym)
        self.original = tuple(tuple(tuple(p) for p in g) for g in spec["groups"])
        images = [
            {s for g in self.original for s in mapped(g, t)} for t in self.orientations
        ]
        sites = set.union(*images)
        self.pairs = sorted(
            {tuple(sorted((s, mate(s)))) for s in sites if mate(s) in sites}
        )
        self.single = sorted([(s,) for s in sites if mate(s) not in sites])
        self.sites = sites
        if sym == MIRROR:
            assert sym in group() and len(set.intersection(*images)) == 17
            assert all(transform(transform(p, sym), sym) == p for p in sites)
            assert (len(sites), len(self.pairs), len(self.single)) == (23, 11, 1)


def project(poly, sym, frozen):
    """Contract each frozen physical dimer with its normalized singlet."""
    answer = {}
    for word, value in poly.items():
        rest, axes = [], {}
        for x, y, z, axis in word:
            site = transform((x, y, z), sym)
            if site in frozen:
                axes.setdefault(frozen[site], []).append(axis)
            else:
                rest.append((*site, axis))
        if all(len(a) == 2 and a[0] == a[1] for a in axes.values()):
            add(answer, tuple(sorted(rest)), (-1) ** len(axes) * value)
    return answer


def physical_poly(record, g):
    answer = {}
    r = physical_record(record, g)
    for w, at in zip(
        quantize(r, g),
        expanded_atoms(r["points"], r["extra"], r["operators"]),
        strict=True,
    ):
        for key, value in at.items():
            add(answer, key, w * value)
    return answer


def add_safe(old, mat, coefficient):
    bound = int(abs(mat.data).max(initial=0)) * int(np.abs(coefficient).max(initial=0))
    assert bound + int(abs(old.data).max(initial=0)) < 2**60
    return old + mat.multiply(coefficient[:, None]).tocsr()


def projected_matrix(spec, record, g, patch, sym, keep, passive=(), mask=0):
    """Integer congruence of one local operator, in a common fused dimer basis."""
    frozen = {s: i for i, pair in enumerate(patch.pairs) if i not in keep for s in pair}
    groups = [pair for i, pair in enumerate(patch.pairs) if i in keep] + patch.single
    base = LocalPencil(
        project(physical_poly(record, g), sym, frozen), {}, declared_groups=groups
    )
    base.passive = [idx for idx, i in enumerate(sorted(keep)) if i in passive]
    base.active = [i for i in range(base.f) if i not in base.passive]
    states, (a, _) = base.matrices(mask)
    _, z = base.states(mask)
    weights = 1 + z.astype(np.int64) % 2
    source = patch.original
    source_count = sum(len(p) == 2 for p in source)
    bonds = tuple(
        tuple(tuple(tuple(p) for p in end) for end in edge) for edge in spec["bonds"]
    )
    grid = spec["denominator"]
    table = occupations(source, source_count, bonds, spec["terms"], grid)
    pattern = np.zeros(len(states), dtype=np.int64)
    for i, pair in enumerate(source[:source_count]):
        image = mapped(pair, sym)
        if image in groups:
            j = groups.index(image)
            pattern |= (((states >> base.offset[j]) & 3) != 0).astype(np.int64) << i
        else:
            assert all(s in frozen for s in image)
    edge_maps = []
    for idx, (left, right) in enumerate(bonds, 1):
        vals = table[idx, pattern]
        if not np.any(vals):
            continue
        poly = project(dot(left, right), sym, frozen)
        if not poly:
            continue
        e = LocalPencil(poly, {}, declared_groups=groups)
        e.active, e.passive = base.active, base.passive
        edge_maps.append((idx, e))
    den = lcm(base.den[0], grid, *(grid * e.den[0] for _, e in edge_maps))
    assert int(np.abs(a.data).max(initial=0)) * (den // base.den[0]) < 2**60
    a = a * (den // base.den[0])
    diag = weights * table[0, pattern] * (den // grid)
    assert int(abs(table[0]).max(initial=0)) * (den // grid) * 2 < 2**60
    a += sparse.diags(diag, format="csr", dtype=np.int64)
    for idx, e in edge_maps:
        st, (em, _) = e.matrices(mask)
        assert np.array_equal(st, states)
        factor = den // (grid * e.den[0])
        assert int(abs(table[idx]).max(initial=0)) * factor < 2**60
        a = add_safe(a, em, table[idx, pattern] * factor)
    a.eliminate_zeros()
    assert a.dtype == np.int64 and (a - a.T).nnz == 0
    return states, a, den, weights
