"""Find independent three-point energy certificates. Only the official replay certifies them."""
import argparse
import json
from pathlib import Path

import cvxpy as cp
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.optimize import minimize


def samples(lower, upper, count, counts=()):
    # Cover the interior, the positive-semidefinite boundary and the cut t <= upper.
    grid = np.linspace(lower, upper, count)
    cuts = [cut for _,cut in counts]
    if cuts:
        grid = np.unique(np.append(grid,cuts))
    i, j = np.triu_indices(len(grid))
    u, v = grid[i], grid[j]
    spread = np.sqrt(np.maximum(0, (1 - u*u) * (1 - v*v)))
    lo = np.maximum(u*v - spread, v)
    hi = np.minimum(u*v + spread, upper)
    ok = lo <= hi + 1e-13
    u, v, lo, hi = (s[ok] for s in (u, v, lo, hi))
    boxes = [np.column_stack([u, v, lo + t*(hi-lo)]) for t in np.linspace(0, 1, count)]
    for cut in cuts:
        ok = (lo <= cut) & (cut <= hi)
        boxes.append(np.column_stack([u[ok],v[ok],np.full(np.count_nonzero(ok),cut)]))
    return np.unique(np.vstack(boxes).round(13),axis=0)


def kernel(u, v, t, degree, order):
    q = np.ones_like(u)
    if order:
        b = t-u*v
        a = (1-u*u)*(1-v*v)
        prev, q = q, b
        for _ in range(1, order):
            prev, q = q, 2*b*q-a*prev
    return np.column_stack([q*u**i*v**j if i == j else q*(u**i*v**j + u**j*v**i)
                            for i in range(degree-order+1) for j in range(i, degree-order+1)])


def features(points, n, degree, legendre, counts=()):
    u, v, t = points.T
    rotation = [(u,v,t), (u,t,v), (v,t,u)]
    cols = [sum(legvander(x, legendre)[:, 1:] for x in (u,v,t))/3 + 1/(n-1)]
    for k in range(degree+1):
        triples = sum(kernel(x,y,z,degree,k) for x,y,z in rotation)/3
        for x in (u,v,t):
            one = np.ones_like(x)
            triples += (2*kernel(one,x,x,degree,k) + kernel(x,x,one,degree,k))/(3*(n-2))
        if k == 0:
            one = np.ones_like(u)
            triples += kernel(one,one,one,degree,0)/((n-1)*(n-2))
        cols.append(triples)
    for mode,cut in counts:
        active = points <= cut if mode=='low' else points >= cut
        cols.append(active.sum(axis=1)/3 - 2/(n*(n-1)))
    potential = sum((2-2*x)**(-0.5) for x in (u,v,t))/3
    return np.column_stack(cols), potential


def solve(grid, n, deg, lpdeg, trace_budget, counts):
    matrix, rhs = features(grid,n,deg,lpdeg,counts)
    lp = cp.Variable(lpdeg, nonneg=True)
    scalars = [lp[i] for i in range(lpdeg)]
    blocks = []
    constraints = [lp <= 4]
    for k in range(deg+1):
        size = deg-k+1
        block = cp.Variable((size,size), symmetric=True)
        blocks.append(block)
        constraints.extend([block >> 0, cp.trace(block) <= trace_budget])
        scalars.extend(block[i,j] for i in range(size) for j in range(i,size))
    for _ in counts:
        multiplier = cp.Variable(nonneg=True)
        constraints.append(multiplier<=2)
        scalars.append(multiplier)
    g = cp.Variable()
    vals = cp.hstack(scalars)
    constraints.append(matrix @ vals + g <= rhs)
    program = cp.Problem(cp.Maximize(g),constraints)
    program.solve(solver='CLARABEL')
    if g.value is None:
        raise RuntimeError(program.status)
    return float(g.value), vals.value, lp.value, [b.value for b in blocks]


def round_certificate(lp, blocks):
    # Round the Gram factor, then multiply over the integers to preserve positivity.
    den = 10**6
    ints = np.rint(np.maximum(lp,0)*den).astype('int64')
    lp_rat = [f'{a}/{den}' for a in ints]
    nums = list(ints/den)
    matrices = []
    for b in blocks:
        d, q = np.linalg.eigh(b)
        factor = np.rint(q * np.sqrt(np.maximum(0,d)) * den).astype('int64')
        gram = factor @ factor.T
        matrices.append([[f'{x}/{den**2}' for x in row] for row in gram])
        nums.extend(gram[i,j]/den**2 for i in range(len(b)) for j in range(i,len(b)))
    return lp_rat, matrices, np.array(nums)


def find_bound(n, lower, upper, deg, lpdeg, trace_budget, raw_path, counts):
    grid = samples(lower, upper, 14, counts)
    dense = samples(lower, upper, 61, counts)
    a, y = features(dense,n,deg,lpdeg,counts)
    for _ in range(14):
        g, coeffs, lp, blocks = solve(grid,n,deg,lpdeg,trace_budget,counts)
        slacks = y - a @ coeffs
        ix = np.argsort(slacks)
        added = []
        for idx in ix:
            if slacks[idx] >= g - 2e-9 or len(added) >= 28:
                break
            pt = dense[idx]
            if all(np.linalg.norm(pt-other) > .038 for other in added):
                added.append(pt)
        if not added:
            break
        grid = np.vstack([grid,added])
    multipliers = [f'{max(0,x):.9f}' for x in coeffs[len(coeffs)-len(counts):]] if counts else []
    lp_rat, matrices, coeffs = round_certificate(lp,blocks)
    coeffs = np.append(coeffs,[float(v) for v in multipliers])
    slacks = y - a @ coeffs
    candidates = []
    best = float(slacks.min())
    # Continuous refinement chooses a buffer for the official interval check.
    for idx in np.argsort(slacks):
        point = dense[idx]
        if any(np.linalg.norm(point-v) < .1 for v in candidates):
            continue
        candidates.append(point)
        def objective(p):
            mat, pot = features(p.reshape(1,3),n,deg,lpdeg,counts)
            return (pot - mat @ coeffs)[0]
        def determinant(p):
            x,y,z = p
            return 1+2*x*y*z - x*x-y*y-z*z
        bounds = []
        for x in point:
            lo,hi = lower,upper
            for mode,cut in counts:
                if x < cut or (x==cut and mode=='low'):
                    hi = min(hi,cut)
                else:
                    lo = max(lo,cut)
            bounds.append((lo,hi))
        opt = minimize(objective,point,method='SLSQP',bounds=bounds,
                       constraints=[{'type':'ineq','fun':determinant}],
                       options={'ftol':1e-13,'maxiter':90})
        if opt.success:
            best = min(best,opt.fun)
        if len(candidates) >= 18:
            break
    raw = {'name':'three-point energy bound','type':'untyped','alpha':str(lower),
           'beta':str(upper),'lp':lp_rat,'F':matrices}
    for (mode,cut),value in zip(counts,multipliers):
        raw['low_b' if mode=='low' else 'high_a'] = str(cut)
        raw['mu_'+mode] = value
    raw_path.write_text(json.dumps({'piece':raw,'sampled_g':best,'n':n},indent=2)+'\n')
    print(n,'degree',deg,'trace budget',trace_budget,'numerical upper on certifiable lower bound',
          best*n*(n-1)/2,flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n',type=int)
    parser.add_argument('output',type=Path)
    parser.add_argument('--degree',type=int,default=3)
    parser.add_argument('--legendre',type=int,default=7)
    parser.add_argument('--lower',type=float,default=-1)
    parser.add_argument('--upper',type=float)
    parser.add_argument('--some-low',type=float)
    parser.add_argument('--some-high',type=float)
    parser.add_argument('--trace-budget',type=float,default=1)
    args = parser.parse_args()
    upper = args.upper if args.upper is not None else (.75 if args.n==9 else .8)
    counts = [(k,x) for k,x in [('low',args.some_low),('high',args.some_high)] if x is not None]
    find_bound(args.n, args.lower, upper, args.degree, args.legendre,
               args.trace_budget,args.output,counts)
