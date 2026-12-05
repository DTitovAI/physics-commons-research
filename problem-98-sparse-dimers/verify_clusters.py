"""Verify the rational triplet-component inequality on all fixed animals.

Numerical Cholesky only proposes an integer matrix. Acceptance tests exact
integer Gram products and exact diagonal dominance with a rational error bound.
Usage: python verify_clusters.py weights.json
"""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path
import json
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import reverse_cuthill_mckee


G = Fraction(63, 100)
H = Fraction(9, 100)
DELTA = Fraction(1, 200)
STEPS = ((1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1))


def grow(shapes):
    result = set()
    for shape in shapes:
        for x,y,z in shape:
            for dx,dy,dz in STEPS:
                site = (x+dx, y+dy, z+dz)
                if site in shape:
                    continue
                points = (*shape, site)
                a,b,c = map(min, zip(*points))
                result.add(tuple(sorted((u-a,v-b,w-c) for u,v,w in points)))
    return result


def adjacency(points, parity):
    g = [[0]*len(points) for _ in points]
    for i,(x,y,z) in enumerate(points):
        for j,(u,v,w) in enumerate(points[:i]):
            if abs(x-u)+abs(y-v)+abs(z-w) != 1:
                continue
            if w != z:
                g[i][j] = g[j][i] = 2
            else:
                horizontal_source = (x+y+z+parity) % 2 == 0
                g[i][j] = 1 if (u!=x) == horizontal_source else -1
                g[j][i] = -g[i][j]
    return g


def canonical(g):
    n = len(g)
    colors = [0]*n
    while True:
        features = [(colors[i], tuple(sorted((e,colors[j]) for j,e in enumerate(row) if e)))
                    for i,row in enumerate(g)]
        ranks = {f:i for i,f in enumerate(sorted(set(features)))}
        new = [ranks[f] for f in features]
        if new == colors:
            break
        colors = new
    cells = [[i for i,c in enumerate(colors) if c==k] for k in sorted(set(colors))]
    return min(tuple(g[p[i]][p[j]] for i in range(n) for j in range(i))
               for parts in product(*(permutations(cell) for cell in cells))
               for p in [sum(parts,())])


def matrix_from_key(n,key):
    g = [[0]*n for _ in range(n)]
    entries = iter(key)
    for i in range(n):
        for j in range(i):
            e = next(entries)
            g[i][j] = e
            g[j][i] = 2 if e==2 else -e
    return g


def rooted_extension(g, source, target):
    component = {source}
    todo = [source]
    while todo:
        i = todo.pop()
        for j,e in enumerate(g[i]):
            if e and j != target and j not in component:
                component.add(j)
                todo.append(j)
    inds = sorted(component)
    restrict = lambda vertices: [[g[i][j] for j in vertices] for i in vertices]
    extra = sum(abs(g[target][v])==1 for v in inds) - 1
    return canonical(restrict(inds)), canonical(restrict(inds+[target])), extra


@lru_cache(maxsize=None)
def spin_matrices(n):
    basis = [s for s in product((-1,0,1),repeat=n) if sum(s)==0]
    lookup = {s:i for i,s in enumerate(basis)}
    size = len(basis)
    pairs = {}
    for i in range(n):
        for j in range(i):
            dot = np.zeros((size,size),dtype=np.int8)
            antisym = np.eye(size,dtype=np.int8)
            for k,s in enumerate(basis):
                dot[k,k] = s[i]*s[j]
                v = list(s)
                v[i],v[j] = v[j],v[i]
                antisym[lookup[tuple(v)],k] -= 1
                for step in (-1,1):
                    if abs(s[i]+step)<=1 and abs(s[j]-step)<=1:
                        v = list(s)
                        v[i] += step
                        v[j] -= step
                        dot[lookup[tuple(v)],k] += 1
            pairs[i,j] = (dot, antisym)
    return size,pairs


def minimum_row_margin(a):
    return int((2*a.diagonal()-np.abs(a).sum(axis=1)).min())


def verify_psd(n, constant, terms):
    size,pairs = spin_matrices(n)
    scale = 1 << 21
    square = scale**2
    scaled = lambda f: (f.numerator*square)//f.denominator
    a = np.eye(size,dtype=np.int64)*scaled(constant)
    err = 1
    total = abs(scaled(constant))
    assert total*10*size < 2**63
    for i,j,exchange,penalty in terms:
        dot,antisym = pairs[i,j]
        e,p = scaled(exchange),scaled(penalty)
        total += abs(e)+abs(p)
        assert total*10*size < 2**63
        a += e*dot.astype(np.int64)+p*antisym.astype(np.int64)
        # Row sums of absolute values are <=3 and <=2, respectively.
        err += 3 + 2
    assert np.array_equal(a,a.T)
    if minimum_row_margin(a) >= err:
        return 'direct'
    order = reverse_cuthill_mckee(csr_matrix(a),symmetric_mode=True)
    a = a[order][:,order]
    proposal = a.astype(float)/square
    proposal.flat[::size+1] -= 0.0015
    factor = np.tril(np.linalg.cholesky(proposal))
    l = np.rint(scale*factor).astype(np.int64)
    max_entry = int(np.abs(l).max())
    # Every scalar product fits in int64 even before cancellations.
    assert size*max_entry**2 < 2**62
    sparse_l = csr_matrix(l)
    gram = (sparse_l @ sparse_l.T).toarray()
    residual = a-gram
    assert int(np.abs(residual).max())*(size+2)<2**63
    margin = minimum_row_margin(residual)
    if margin < err:
        raise ArithmeticError(f'Integral Gram residual margin {margin} < {err}, size {size}')
    return 'gram'


def verify(parameters):
    top = parameters['maximum']
    assert top == 7 and set(parameters) == {'maximum', 'alpha', 'rates', 'multipliers'}
    weights = {tuple(k):Fraction(v) for k,v in parameters['rates']}
    multipliers = {tuple(k):Fraction(v) for k,v in parameters['multipliers']}
    multiplier_lengths = {len(k) for k in multipliers}
    alpha = Fraction(parameters['alpha'])
    assert alpha == Fraction(1,2) and all(v>0 for v in (*weights.values(),*multipliers.values()))
    shapes = {((0,0,0),)}
    history = []
    checked = set()
    for n in range(1,top+1):
        budgets = {}
        for shape in shapes:
            sites = set(shape)
            for parity in (0,1):
                key = canonical(adjacency(shape,parity))
                outgoing = Fraction(0)
                if n < top:
                    for x,y,z in shape:
                        axis = (x+y+z+parity)%2
                        for sign in (-1,1):
                            target = (x+sign,y,z) if axis==0 else (x,y+sign,z)
                            if target in sites:
                                continue
                            tx,ty,tz = target
                            count = sum((tx+dx,ty+dy,tz) in sites for dx,dy,_ in STEPS[:4])
                            boost = Fraction(1)
                            if n*(n+1)//2 in multiplier_lengths:
                                dest = canonical(adjacency((*shape,target),parity))
                                boost = multipliers.get(dest,Fraction(1))
                            outgoing += weights[key]*(1+alpha*(count-1))*boost
                budgets[key] = max(budgets.get(key,0),outgoing)
        counts = defaultdict(int)
        for key,cost in sorted(budgets.items()):
            g = matrix_from_key(n,key)
            terms = []
            for i in range(n):
                for j in range(i):
                    v = g[i][j]
                    if v==2:
                        terms.append((i,j,H,Fraction(0)))
                    elif abs(v)==1:
                        s,t = (i,j) if v==1 else (j,i)
                        lower,upper,extra = rooted_extension(g,s,t)
                        rate = weights[lower]*(1+alpha*extra)*multipliers.get(upper,Fraction(1))
                        terms.append((i,j,G/2,-G**2/(4*rate)))
            counts[verify_psd(n,n-DELTA-cost,terms)] += 1
            checked.add(key)
        record = dict(size=n, fixed_animals=len(shapes), proved=len(budgets),
                      direct=counts['direct'], gram=counts['gram'])
        history.append(record)
        print(json.dumps(record),flush=True)
        if n<top:
            shapes = grow(shapes)
    assert set(weights) == {k for k in checked if len(k)<top*(top-1)//2}
    assert set(multipliers)<=checked
    assert [x['fixed_animals'] for x in history] == [1,3,15,86,534,3481,23502]
    assert [x['proved'] for x in history] == [1,2,6,24,99,490,2534]
    return history


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    verify(json.loads(Path(sys.argv[1]).read_text()))
