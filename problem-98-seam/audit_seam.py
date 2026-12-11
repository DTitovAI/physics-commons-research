"""Rebuild the twelve physical spins directly, using swaps in the spin-z basis."""

import argparse
from fractions import Fraction as F
import json
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse

from cells import T, sectors
from verify_join import ANCHOR, integer_matrix, positive_integer_block, weights


def physical():
    # Consecutive pairs are A0, B0, A1, B1, A2, B2. Number the tips using
    # physical sites, independently of the singlet/triplet code in cells.py.
    pairs = [[(0, 0), (1, 1)], [(2, -1), (1, 0)],
             [(1, 0), (0, 1)], [(1, -1), (2, 0)],
             [(0, 0), (1, 1)], [(2, -1), (1, 0)]]
    sites = [(x, y, i // 2) for i, pair in enumerate(pairs) for x, y in pair]
    a, b, c, d, p, q, va, vb = ANCHOR
    swaps = {}
    constant = F(0)
    def bond(i, j, value):
        key = tuple(sorted((i, j)))
        swaps[key] = swaps.get(key, F(0)) + value
    for n, value in enumerate((a/2, b/2, c, d, a/2, b/2)):
        constant += value/2
        bond(2*n, 2*n+1, value/2)
    def exchange(i, j, weight):
        nonlocal constant
        constant -= weight/4
        bond(i, j, weight/2)
    for dimer, tip, w in ((0, 3, p/2), (3, 4, q), (4, 11, p/2)):
        for site in (2*dimer, 2*dimer+1):
            assert sum(abs(x-y) for x,y in zip(sites[site], sites[tip])) == 1
            exchange(site, tip, w)
    for lower, upper, w in ((0, 2, va/2), (2, 4, va/2),
                            (1, 3, vb/2), (3, 5, vb/2)):
        for i in (2*lower, 2*lower+1):
            for j in (2*upper, 2*upper+1):
                exchange(i, j, w)
    den = lcm(64, constant.denominator, *(w.denominator for w in swaps.values()))
    basis = [s for s in range(1<<12) if s.bit_count() == 6]
    index = {s: j for j, s in enumerate(basis)}
    mat = np.eye(len(basis), dtype=np.int64) * int(den * constant)
    for j, state in enumerate(basis):
        for (x, y), value in swaps.items():
            change = ((state>>x) ^ (state>>y)) & 1
            other = state ^ ((change<<x) | (change<<y))
            mat[index[other], j] += int(den * value)
    v = np.zeros(len(basis), dtype=np.int64)
    for j, state in enumerate(basis):
        codes = [(state>>(2*i)) & 3 for i in range(6)]
        if all(code in (1, 2) for code in codes):
            v[j] = (-1)**codes.count(1)
    assert list(mat.shape) == [924, 924] and v@v == 64
    assert np.array_equal(mat, mat.T) and not np.any(mat@v)
    return mat, den, v


def run(output):
    mat, den, v = physical()
    trace = F(int(mat.trace()), den)
    second = F(sum(int(x)**2 for x in mat[mat.nonzero()]), den**2)
    with TemporaryDirectory() as tmp:
        gram = positive_integer_block(sparse.csr_matrix(mat + (den//64)*np.outer(v,v)), tmp)
    unit = weights(T, F(1), [F(0)]*9)
    traces, squares = [], []
    def check(mask, sign, raw, raw_den, wt, occ, features, exchanges):
        m, d = integer_matrix(None, 1, wt, features, exchanges, unit)
        traces.append(sum(F(int(x), int(n)*d) for x,n in zip(m.diagonal(), wt)))
        coo = m.tocoo()
        squares.append(sum(F(int(x)**2, d*d*int(wt[i])*int(wt[j]))
                           for x,i,j in zip(coo.data, coo.row, coo.col)))
    sectors("seam", check)
    assert trace == sum(traces) and second == sum(squares)
    output.write_text(json.dumps(dict(physical_sites=12, zero_magnetization_order=924,
        singlet_support=int(v@v), trace=str(trace), squared_trace=str(second),
        singlet_projector_lift=1, direct_gram=gram, matched_block_traces=len(traces)),
        indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    run(args.output)
