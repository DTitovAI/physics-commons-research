"""Certify an open spin-2 block gap by integer residuals, then lift it to every long ring.

NumPy's eigensolver proposes a trial subspace. Every acceptance test on that
subspace uses integer or rational arithmetic. --integer-only also uses int64
instead of the exact-integer range of binary64 for the dense Gram products.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
import json
import numpy as np

MATRIX_UNIT = 1 << 22
VECTOR_UNIT = 1 << 23


def occupation_basis(sites):
    return [x for x in product(range(5), repeat=sites) if sum(x) == 2*sites]


def sector_orbits(states, reflection, reversal):
    """Return normalized signed-orbit data for site reflection and spin reversal."""
    representatives, sizes, indices = [], [], {}
    seen = set()
    for x in states:
        if x in seen:
            continue
        opposite = tuple(4-a for a in x)
        orbit = (x, x[::-1], opposite, opposite[::-1])
        signed = dict(zip(orbit, (1, reflection, reversal, reflection*reversal)))
        seen.update(orbit)
        if any(signed[v] != sign for v, sign in zip(orbit, (1, reflection, reversal, reflection*reversal))):
            continue
        col = len(sizes)
        representatives.append(x)
        sizes.append(len(signed))
        indices.update((v, (col, sign)) for v, sign in signed.items())
    return representatives, sizes, indices


def rounded_sector(weights, sector):
    """Lower triangle by signed orbit aggregation, then reflect it exactly."""
    reps, sizes, indices = sector
    mat = np.zeros((len(reps), len(reps)), dtype=np.int64)
    for col, x in enumerate(reps):
        for j,w in enumerate(weights):
            a,b = x[j:j+2]
            for c in range(max(0,a+b-4),min(4,a+b)+1):
                d = a+b-c
                y = x[:j]+(c,d)+x[j+2:]
                if y not in indices:
                    continue
                row, sign = indices[y]
                if row < col:
                    continue
                numer = (MATRIX_UNIT*w)**2 * sizes[col]*comb(4,a)*comb(4,b)*comb(4,c)*comb(4,d)
                value = isqrt(numer//sizes[row])//comb(8,a+b)
                mat[row,col] += sign*value
    return mat + np.tril(mat, -1).T


def verified_gram(q, use_int):
    # In each dot product Cauchy-Schwarz bounds even the sum of ABSOLUTE
    # products by the largest squared column norm. Binary64 then computes the
    # same integer as a classical dot product, including with FMA.
    n = q.shape[0]
    largest = int(np.max(np.abs(q)))
    assert n*largest**2 < 2**63
    max_norm = int(np.max(np.sum(q*q, axis=0)))
    assert max_norm < 2**52
    if use_int:
        gram = np.einsum('ki,kj->ij', q, q, dtype=np.int64, optimize=False)
    else:
        doubles = q.astype(np.float64)
        gram = np.rint(doubles.T @ doubles).astype(np.int64)
    assert q.shape[1] * (max_norm + VECTOR_UNIT**2) < 2**63
    gram.flat[::gram.shape[0]+1] -= VECTOR_UNIT**2
    return F(int(np.max(np.sum(np.abs(gram), axis=1))), VECTOR_UNIT**2)


def verify_sector(mat, weights, use_int):
    values, vectors = np.linalg.eigh(mat.astype(np.float64)/MATRIX_UNIT)
    keep = values > 0.05
    q = np.rint(vectors[:,keep]*VECTOR_UNIT).astype(np.int64)
    d = np.rint(values[keep]*MATRIX_UNIT).astype(np.int64)
    delta = verified_gram(q, use_int)
    assert 0 <= delta < 1
    # Bound every int64 accumulation, including row and column absolute sums.
    max_m = int(np.max(np.sum(np.abs(mat), axis=1)))
    max_q = int(np.max(np.abs(q)))
    assert (max_m+int(np.max(np.abs(d))))*max_q < 2**62
    cols = np.zeros(len(d), dtype=np.int64)
    max_row = 0
    for i, row in enumerate(mat):
        nz = np.flatnonzero(row)
        res = row[nz] @ q[nz,:] - q[i,:]*d
        absres = np.abs(res)
        assert int(absres.max())*max(mat.shape[0],len(d)) < 2**62
        cols += absres
        max_row = max(max_row,int(np.sum(absres)))
    residual = F(max(max_row,int(np.max(cols))), MATRIX_UNIT*VECTOR_UNIT)
    local_error = F((5*len(weights))**2,MATRIX_UNIT)
    bound = ((1-delta)*F(int(d.min()),MATRIX_UNIT)-residual)/(1+delta)-local_error
    # Rounded downward for human-readable, replayable margins.
    return {'size':len(mat), 'positive_trial_columns':len(d),
            'local_lower_milli':int(bound*1000)}


def kernel_dimension(sites):
    # Subtract one singlet bracket per open bond and count the middle weight.
    p = [1]
    for degree in [3]+[2]*(sites-2)+[3]:
        new = [0]*(len(p)+degree)
        for i,x in enumerate(p):
            for j in range(degree+1):
                new[i+j] += x
        p = new
    return p[(len(p)-1)//2]


def calculate(weights, use_int):
    n = len(weights)+1
    states = occupation_basis(n)
    assert weights == weights[::-1] and min(weights)>0
    sectors = []
    for reflect, reverse in product((1,-1),repeat=2):
        block = rounded_sector(weights,sector_orbits(states,reflect,reverse))
        sectors.append(verify_sector(block, weights, use_int))
    assert sum(x['size'] for x in sectors) == len(states)
    assert sum(x['positive_trial_columns'] for x in sectors)+kernel_dimension(n) == len(states)
    local = F(min(x['local_lower_milli'] for x in sectors),1000)
    overlaps = [sum(a*b for a,b in zip(weights,weights[d:])) for d in range(len(weights))]
    assert overlaps[1] >= max(overlaps[2:],default=0)
    lifted = (sum(weights)*local-overlaps[0]+overlaps[1])/overlaps[1]
    return {'weights': weights, 'sector_checks':sectors, 'zero_weight_dimension':len(states),
            'zero_weight_kernel_dimension':kernel_dimension(n),'block_lower':str(local),
            'overlaps':overlaps,'periodic_lower':str(lifted),'periodic_min_length':2*len(weights)+1}


if __name__ == '__main__':
    parser = ArgumentParser()
    parser.add_argument('--integer-only', action='store_true')
    parser.add_argument('--weights', type=int, nargs='+', default=[10,14,16,16,14,10])
    args=parser.parse_args()
    print(json.dumps(calculate(args.weights,args.integer_only),indent=2))
