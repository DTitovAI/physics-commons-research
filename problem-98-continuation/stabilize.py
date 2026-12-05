"""Maximize the minimum local energy with fixed exchange and an adaptive trust region."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from quadratic import add_quadratic, enable, transfers
from conditional import add_conditionals
from fast_search import Pencil as OriginalPencil, seed_weights
from scipy.sparse.linalg import ArpackNoConvergence, eigsh
from scipy.linalg import eigh
from gauges import extend
from mixed_cells import Mixed, shapes
from interactions import add_products
from bootstrap import inject


class Pencil(OriginalPencil):
    def rays(self,w,rng):
        mat=self.template
        mat.data=self.design@w
        n=mat.shape[0]
        if n<=120:
            vals,vs=eigh(mat.toarray(),subset_by_index=[0,min(n-1,2)],check_finite=False)
        else:
            start=rng.standard_normal(n)
            if self.previous is not None:
                start=self.previous+start*(1e-4/np.sqrt(n))
            try:
                vals,vs=eigsh(mat,k=1,which='SA',v0=start,ncv=28,tol=2e-8,maxiter=550)
            except ArpackNoConvergence:
                if n<=1450:
                    vals,vs=eigh(mat.toarray(),subset_by_index=[0,0],check_finite=False)
                else:
                    vals,vs=eigsh(mat,k=1,which='SA',v0=rng.standard_normal(n),
                                  ncv=64,tol=1e-7,maxiter=3000)
        self.previous=vs[:,0]
        return [(val,-np.asarray((vec[self.row]*vec[self.col])@self.design).ravel())
                for val,vec in zip(vals,vs.T)]


def prepare(name, start, limit=70, normalize_count=True):
    inherited = name.endswith('!')
    name=name.rstrip('!')
    name, marker, extra_count = name.partition('+')
    family=shapes()
    base, fringe=family['roof2u']
    for suffix, additions in [('v1', [(1,1,1)]), ('v2', [(2,-1,1)]),
                              ('bridge', [(1,1,1),(2,-1,1)]),
                              ('lower', [(0,0,-1),(1,1,-1)])]:
        family['roof-'+suffix]=(base,fringe+additions)
    # Complete a formerly single boundary spin to close a directed planar square.
    for label,dimer in [('a',(1,-1,0)),('b',(1,1,0))]:
        from mixed_cells import endpoints
        old=[x for x in fringe if x not in endpoints(dimer)]
        family['ring-'+label]=(base+[dimer],old)
        family['ring-'+label+'v']=(base+[dimer],old+[(1,1,1)])
    doubles=[(1,-1,0),(1,1,0)]
    family['double-ring']=(base+doubles,[x for x in fringe if not any(x in endpoints(c) for c in doubles)])
    points, extra = family[name]
    cell = extend(Mixed(points, extra), 2)
    add_conditionals(cell)
    transfers(cell)
    add_quadratic(cell, 'neighbors', limit)
    if marker:
        print('four-group operators',add_products(cell, int(extra_count)), flush=True)
    weights = inject(cell,start) if inherited else seed_weights(cell,start)
    codes = np.zeros(cell.dim, dtype=np.int64)
    passive = sorted(set(range(cell.n)) - cell.active_dimers)
    for j, i in enumerate(passive):
        codes += cell.qs[i].astype(np.int64) << j
    occupation = np.sum(np.array(cell.qs), axis=0)
    labels = np.unique(codes)
    blocks = []
    for label in labels:
        idx = np.flatnonzero(codes == label)
        parts=[m[idx, :][:, idx] for m in cell.parts]
        if normalize_count:
            scale=sparse.diags(occupation[idx] ** -.5,format='csr')
            parts=[scale @ m @ scale for m in parts]
        blocks.append(Pencil(parts))
    cell.parts.clear()
    return cell, weights, blocks


def search(name, record, goal, count, out):
    cell, initial, blocks = prepare(name, record)
    orb = np.asarray(cell.orbits)
    q, p = orb == 'q', orb == 'p'
    vert = np.where(orb == 'v', 1., np.where(orb == 'w', .5, 0.))
    eq = np.column_stack((np.vstack((q, p, vert)), np.zeros(3)))
    beq = np.array([1., 2 * goal, .09])
    center = initial.copy()
    center[p] *= 2 * goal / np.sum(center[p])
    w = center.copy()
    size = len(w)
    scale = np.where(orb == 'gauge', .5, 1.)
    lower = np.where(orb == 'gauge', -.12, 0.)
    upper = np.where(orb == 'gauge', .12, 2.)
    obj = np.r_[np.zeros(size), -1.]
    rng = np.random.default_rng(838)
    cut, current_val, best = [], -np.inf, 0.
    trust, predicted = .0008, np.inf
    for iteration in range(count):
        rays = sorted((v for block in blocks for v in block.rays(w, rng)), key=lambda r:r[0])
        true = rays[0][0]
        cut.extend(b for val, b in rays)
        shift = max(0., -true) + 1e-8
        cost = cell.n * shift / .82
        guarantee = goal / (1 + cost)
        if guarantee > best:
            best = guarantee
            safe = w.copy()
            safe[q] += shift
            for j, d in enumerate(cell.names):
                if d[0] in ('v','w'):
                    safe[d[1]] += cost * w[j]
                    if d[0] == 'v':
                        safe[d[2]] += cost * w[j]
            safe[vert>0] *= 1 + cost
            safe /= 1 + cost
            result = dict(points=cell.points, extra=cell.extra, operators=cell.names,
                          weights=safe.tolist(), lower=best, target=goal, iteration=iteration)
            out.write_text(json.dumps(result) + '\n')
        gain = true - current_val
        if gain > 1e-11:
            if np.isfinite(current_val):
                rho = gain / max(predicted - current_val, 1e-10)
                if rho > .6:
                    trust = min(.015, 1.5 * trust)
                elif rho < .08:
                    trust = max(.00004, .8 * trust)
            current_val = true
            center = w.copy()
        else:
            trust = max(.00004, .73 * trust)
        if iteration % 5 == 0:
            print(iteration, 'safe', best, 'eigenvalue', current_val, 'trust', trust, flush=True)
        if true > 2e-6:
            break
        inequalities = np.column_stack((np.asarray(cut), np.ones(len(cut))))
        bounds = list(zip(np.maximum(lower, center - trust*scale), np.minimum(upper, center + trust*scale)))
        model = linprog(obj, A_ub=inequalities, b_ub=np.zeros(len(cut)),
                        A_eq=eq, b_eq=beq, bounds=bounds+[(None, None)], method='highs')
        if not model.success:
            raise RuntimeError(model.message)
        w, predicted = model.x[:-1], model.x[-1]
        if len(cut) > 550:
            # Keep the inequalities closest to the current center or proposed trial.
            rank = np.maximum(inequalities[:,:-1] @ center, inequalities[:,:-1] @ w)
            retained = np.argsort(rank)[-350:]
            cut = [cut[i] for i in sorted(retained)]
    return best


if __name__ == '__main__':
    p=argparse.ArgumentParser()
    p.add_argument('shape');p.add_argument('seed',type=Path);p.add_argument('target',type=float)
    p.add_argument('out',type=Path);p.add_argument('--steps',type=int,default=100)
    args=p.parse_args()
    enable()
    print(search(args.shape,json.loads(args.seed.read_text()),args.target,args.steps,args.out), flush=True)
