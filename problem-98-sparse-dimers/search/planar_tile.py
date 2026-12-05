"""Variational test on products of identical open rectangular tiles.

Twirl the tile density operator by spin rotations independently on each tile.
Then all crossing two-spin terms have zero expectation.  Only internal bonds
are needed.  The internal intradimer coupling is normalized to one.
"""
import argparse
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def tile_bonds(width, height, origin):
    sites = [(x + origin[0], y + origin[1])
             for y in range(height) for x in range(width)]
    ids = {p: i for i, p in enumerate(sites)}
    dimers, plane = [], []
    for i, (x, y) in enumerate(sites):
        for other in [(x + 1, y), (x, y + 1)]:
            if other in ids:
                plane.append((i, ids[other]))
        if x % 2 == 0:
            # The two diagonal families have even-even lower left corners
            # for rising diagonals and odd-odd for falling diagonals.
            other = (x + (1 if y % 2 == 0 else -1), y + 1)
            if other in ids:
                dimers.append((i, ids[other]))
    return dimers, plane


def half_filling(n):
    return np.array(sorted(sum(1 << p for p in bits)
                           for bits in combinations(range(n), n // 2)),
                    dtype=np.int32)


def bonds_matrix(states, bonds):
    n = len(states)
    diag = np.zeros(n, dtype=np.int32)
    rows, cols = [], []
    for i, j in bonds:
        different = ((states >> i) ^ (states >> j)) & 1
        diag += 1 - 2 * different
        positions = np.flatnonzero(different).astype(np.int32)
        dests = np.searchsorted(states, states[positions] ^ ((1 << i) | (1 << j)))
        rows.append(positions)
        cols.append(dests.astype(np.int32))
    ind = np.arange(n, dtype=np.int32)
    r = np.concatenate(rows + [ind])
    c = np.concatenate(cols + [ind])
    data = np.full(len(r), 2, dtype=np.int32)
    data[-n:] = diag
    return coo_matrix((data, (r, c)), shape=(n, n)).tocsr()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('width', type=int)
    parser.add_argument('height', type=int)
    parser.add_argument('--origin', nargs=2, type=int, default=(0, 1))
    parser.add_argument('--g', type=float, default=63/88)
    args = parser.parse_args()
    n = args.width * args.height
    states = half_filling(n)
    d, p = tile_bonds(args.width, args.height, args.origin)
    hd = bonds_matrix(states, d)
    hp = bonds_matrix(states, p)
    H = hd + args.g * hp
    initial = np.random.default_rng(197).normal(size=len(states))
    val, vec = eigsh(H, k=1, which='SA', tol=3e-12, v0=initial)
    v = vec[:, 0]
    ad = v @ (hd @ v)
    ap = v @ (hp @ v)
    print(dict(shape=[args.width, args.height], origin=args.origin,
               Nd=len(d), Np=len(p), dim=len(v), g=args.g,
               e=float(val[0] / (4*n)), trial_crossing=float((-1.5*n-ad)/ap)),
          flush=True)


if __name__ == '__main__':
    main()
