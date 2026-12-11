"""Test three-layer variational states built from singlets of stacked empty plaquettes."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh

from verify_ribbons import gram_prover


def local_bonds():
    p = [(0, 1), (1, 1), (1, 2), (0, 2)]
    sites = [(*u, z) for z in range(3) for u in p]
    bonds = [(4*z+j, 4*z+(j+1)%4, F(63,100)) for z in range(3) for j in range(4)]
    vertical = []
    for x in range(-1, 2):
        for y in range(0, 3):
            if (x-y) % 2:
                continue
            for z in range(2):
                diags = [[(x, y), (x+1, y+1)], [(x+1, y), (x, y+1)]]
                low = diags[(x+z) % 2]
                high = diags[1-(x+z) % 2]
                assert len(set(low) & set(p)) <= 1 and len(set(high) & set(p)) <= 1
                for a in set(low) & set(p):
                    for b in set(high) & set(p):
                        vertical.append((sites.index((*a,z)), sites.index((*b,z+1))))
    assert len(vertical) == len(set(vertical))
    assert len({i for i, j in vertical if i < 4}) == 4
    assert len({j for i, j in vertical if j >= 8}) == 4
    return bonds + [(i, j, F(27,200)) for i, j in vertical], vertical


def check(scratch):
    bonds, edges = local_bonds()
    basis = np.array([b for b in range(1 << 12) if b.bit_count() == 6])
    ix = np.arange(len(basis))
    ident = sparse.eye(len(basis), dtype=np.int64, format="csr")
    mat = 3600*ident  # 800 times (3/4) times six dimers per three-layer tile.
    for i, j, value in bonds:
        flip = ((basis >> i) ^ (basis >> j)) & 1
        new = basis ^ (flip*((1 << i) | (1 << j)))
        sw = sparse.csr_matrix((np.ones(len(ix), dtype=np.int64), (np.searchsorted(basis,new), ix)),
                               shape=ident.shape)
        factor = value*200
        assert factor.denominator == 1
        mat += int(factor)*(2*sw-ident)
    assert (mat - mat.T).nnz == 0
    e = eigsh(mat.astype(float), k=1, which="SA",
              v0=np.random.default_rng(1211).normal(size=len(ix)), tol=1e-11,
              return_eigenvectors=False)[0] / (800*6)
    # The numerical value only proposes a lower endpoint on a rational grid.
    numerator = int(np.floor(10000*e))
    lower = F(numerator, 10000)
    integers = mat*lower.denominator - int(lower.numerator*800*6)*ident
    with TemporaryDirectory(dir=scratch) as tmp:
        cert = gram_prover()(integers, tmp, bits=29, shift_bits=19)
    assert cert["min_integer_margin"] > 0

    # Begin with a product of singlets of adjoining pairs. Filtering with
    # the scalar Hamiltonian preserves total spin zero exactly.
    seed = np.ones(len(basis), dtype=np.int64)
    for i in range(0,12,2):
        code = (basis >> i) & 3
        seed *= (code == 1).astype(np.int64) - (code == 2).astype(np.int64)
    assert seed @ seed == 64
    rr, cc = mat.nonzero()
    weights = mat[rr, cc].A1.tolist()
    entries = list(zip(rr.tolist(), cc.tolist(), weights))
    def action(vec):
        out = [0]*len(vec)
        for i,j,v in entries:
            out[i] += v*vec[j]
        return out
    v = seed.tolist()
    for _ in range(100):
        mv = action(v)
        v = [9500*x-y for x,y in zip(v,mv)]
    upper = F(sum(x*y for x,y in zip(v,action(v))), 4800*sum(x*x for x in v))
    high = F(-(-upper.numerator*10000 // upper.denominator), 10000)
    assert F(0) < lower <= upper <= high and high-lower <= F(1,5000)
    return dict(vertical_edges=edges, dimension=len(ix), lower_per_dimer=str(lower),
                upper_per_dimer=str(high), positive_integer_margin=cert["min_integer_margin"],
                krylov_steps=100)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch", type=Path, default=None)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(json.dumps(check(args.scratch), indent=2))
