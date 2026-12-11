"""Verify the rational rectangular certificates and their assembly into dimer ribbons."""

import argparse
from collections import defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as F
import hashlib
import json
from math import comb
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
G = F(63, 100)
H = F(9, 100)
LENGTH = 4
WIDTH = 2


def cell(phase):
    sites = [(x, y) for x in range(LENGTH) for y in range(WIDTH)]
    terms = []
    for i, (x, y) in enumerate(sites):
        terms.append((("projector", y, (x + y + phase) % 2), (i,)))
    for i, (x, y) in enumerate(sites):
        horizontal = (x + y + phase) % 2 == 0
        for sign in (-1, 1):
            hop = (x + sign, y) if horizontal else (x, y + sign)
            if hop in sites:
                label = ("along", y, sign) if horizontal else ("across", y, hop[1])
                terms.append((label, (i, sites.index(hop), int(sign > 0))))
    return sites, terms


def read_weights(path):
    record = json.loads(path.read_text())
    den = record["denominator"]
    a = F(record["onsite_total"])
    assert type(den) is int and 1 <= den <= 10**7 and 0 < a < 1
    totals = defaultdict(int)
    for phase, weights in enumerate(record["numerators"]):
        _, terms = cell(phase)
        assert len(terms) == len(weights)
        for (tag, _), w in zip(terms, weights, strict=True):
            assert type(w) is int and abs(w) <= 2 * den
            totals[tag] += w
    assert len(record["numerators"]) == 2 and len(totals) == 10
    for tag, v in totals.items():
        assert F(v, den) == (a if tag[0] == "projector" else G)
    return den, a, record["numerators"]


def spin_matrix_for(k, terms, weights, denominator):
    basis = np.array([b for b in range(1 << (2*k)) if b.bit_count() == k], dtype=np.int64)
    n = len(basis)
    indices = np.arange(n)
    identity = sparse.eye(n, format="csr", dtype=np.int64)

    def swap(i, j):
        flip = ((basis >> i) ^ (basis >> j)) & 1
        image = basis ^ (flip * ((1 << i) | (1 << j)))
        rows = np.searchsorted(basis, image)
        assert np.array_equal(basis[rows], image)
        return sparse.csr_matrix((np.ones(n, dtype=np.int64), (rows, indices)), shape=(n, n))

    mat = sparse.csr_matrix((n, n), dtype=np.int64)
    for (_, args), w in zip(terms, weights, strict=True):
        if len(args) == 1:
            i, = args
            mat += 2*w*(identity + swap(2*i, 2*i+1))
        else:
            i, j, tip = args
            t = 2*j + tip
            mat += 2*w*(swap(2*i, t) + swap(2*i+1, t) - identity)

    # The physical operator is mat/(4*denominator). The added rank-one
    # term lifts the known vacuum only, leaving every other eigenvalue alone.
    singlet = np.ones(n, dtype=np.int64)
    for i in range(k):
        code = (basis >> (2*i)) & 3
        singlet *= (code == 1).astype(np.int64) - (code == 2).astype(np.int64)
    assert singlet @ singlet == 2**k and not np.any(mat @ singlet)
    col = sparse.csr_matrix(singlet[:, None])
    mat += max(1, denominator // (2**k)) * (col @ col.T)
    mat.eliminate_zeros()
    assert (mat - mat.T).nnz == 0
    return mat, basis


def symmetry_blocks(mat, basis):
    # Spatial inversion reverses each dimer tip. Global spin inversion
    # and spatial inversion are commuting involutive bit permutations.
    ix = np.arange(len(basis))
    all_bits = (1 << (2*LENGTH*WIDTH)) - 1
    flip = np.searchsorted(basis, all_bits ^ basis)
    image = np.zeros_like(basis)
    for bit in range(2*LENGTH*WIDTH):
        image |= ((basis >> bit) & 1) << (2*LENGTH*WIDTH - 1 - bit)
    rev = np.searchsorted(basis, image)
    assert np.array_equal(basis[rev], image)
    assert np.array_equal(flip[flip], ix) and np.array_equal(rev[rev], ix)
    assert np.array_equal(flip[rev], rev[flip])
    for p in (flip, rev):
        assert (mat[p, :][:, p] - mat).nnz == 0
    perms = np.array([ix, flip, rev, flip[rev]])
    reps = ix[np.min(perms, axis=0) == ix]
    total = 0
    for s in (1, -1):
        for t in (1, -1):
            signs = np.array([1, s, t, s*t], dtype=np.int64)
            keep = np.all((perms[:, reps] != reps) | (signs[:, None] == 1), axis=0)
            selected = reps[keep]
            rows = perms[:, selected].ravel()
            cols = np.tile(np.arange(len(selected)), 4)
            data = np.repeat(signs, len(selected))
            U = sparse.csr_matrix((data, (rows, cols)), shape=(len(ix), len(selected)))
            B = (U.T @ mat @ U).tocsr()
            B.eliminate_zeros()
            B.sort_indices()
            total += B.shape[0]
            assert (B - B.T).nnz == 0
            yield (s, t), B
    assert total == len(ix)


def physical_geometry(lx, ly, z, offset, swap_axes, den, a, nums):
    # Reconstruct each arrow from the two physical corners off the strong
    # diagonal, independently of cell(). Physical periods are multiples of 4.
    assert lx % 4 == ly % 4 == 0
    anchors = [(x, y) for x in range(lx) for y in range(ly) if (x-y) % 2 == 0]

    def strong(anchor):
        x, y = anchor
        corners = [(x, y), (x, (y+1) % ly), ((x+1) % lx, y), ((x+1) % lx, (y+1) % ly)]
        ids = (0, 3) if (x+z) % 2 == 0 else (1, 2)
        return [corners[i] for i in ids], [corners[i] for i in range(4) if i not in ids]

    owner = {p: anchor for anchor in anchors for p in strong(anchor)[0]}
    want = {("Q", st): a * den for st in anchors}
    got = defaultdict(int)
    by_target_sign = {}
    for st in anchors:
        x, y = st
        u, v = (x-y)//2, (x+y)//2
        row = u if swap_axes else v
        horizontal = (x + z + int(swap_axes)) % 2 == 0
        for sign in (-1, 1):
            du, dv = (sign, 0) if horizontal else (0, sign)
            if swap_axes:
                du, dv = dv, du
            end = ((x+du+dv) % lx, (y-du+dv) % ly)
            tips = [p for p in strong(st)[1] if owner[p] == end]
            assert len(tips) == 1
            by_target_sign[(end, int(sign > 0))] = tips[0]
            if horizontal or ((row-offset) % 2 == 0) == (sign == 1):
                want[("B", st, tips[0])] = G*den
    for st in anchors:
        x, y = st
        u, v = (x-y)//2, (x+y)//2
        start, row = (v, u) if swap_axes else (u, v)
        if (row-offset) % 2:
            continue
        phase = (start + row + z + int(swap_axes)) % 2
        points, terms = cell(phase)
        def physical(xx, yy):
            du, dv = (yy, xx) if swap_axes else (xx, yy)
            return ((x+du+dv) % lx, (y-du+dv) % ly)
        ids = [physical(xx, yy) for xx, yy in points]
        assert len(set(ids)) == len(ids)
        for (_, args), weight in zip(terms, nums[phase], strict=True):
            if len(args) == 1:
                got[("Q", ids[args[0]])] += weight
            else:
                i, j, tip = args
                got[("B", ids[i], by_target_sign[(ids[j], tip)])] += weight
    assert dict(got) == want
    return len(want)


def gram_prover():
    candidates = (HERE.parent / "problem-98-overlap",
                  HERE.parents[1] / "research-2026-12-05" / "problem-98-overlap")
    root = next(p for p in candidates if (p / "bounded_gram.py").is_file())
    sys.path.insert(0, str(root))
    from bounded_gram import verify_disk_gram

    def verify(matrix, directory, **kwargs):
        with redirect_stdout(sys.stderr):
            return verify_disk_gram(matrix, directory, **kwargs)

    return verify


def check(weights_path, scratch):
    verify_disk_gram = gram_prover()
    den, a, nums = read_weights(weights_path)
    geometry = [physical_geometry(lx, ly, z, off, axes, den, a, nums)
                for lx, ly in ((8, 8), (8, 12), (12, 16))
                for z in range(2) for off in range(2) for axes in (False, True)]
    reports = []
    for phase, weights in enumerate(nums):
        sites, terms = cell(phase)
        mat, basis = spin_matrix_for(len(sites), terms, weights, den)
        for chars, block in symmetry_blocks(mat, basis):
            with TemporaryDirectory(dir=scratch) as tmp:
                proof = verify_disk_gram(block, tmp, tile=256, bits=29, shift_bits=18)
            assert proof["min_integer_margin"] > 0
            reports.append(dict(phase=phase, characters=chars, dimension=block.shape[0],
                                grid=proof["grid"], margin=proof["min_integer_margin"]))
    assert sum(r["dimension"] for r in reports) == 2 * comb(16, 8)
    return dict(weights_sha256=hashlib.sha256(weights_path.read_bytes()).hexdigest(),
                onsite=str(a), gap=str(1-a-3*H/2), physical_geometry_checks=len(geometry),
                geometry_terms=sorted(set(geometry)), exact_blocks=reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weights", type=Path, default=HERE / "ribbon_weights.json")
    parser.add_argument("--scratch", type=Path, default=None)
    opts = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(check(opts.weights, opts.scratch), indent=2))
