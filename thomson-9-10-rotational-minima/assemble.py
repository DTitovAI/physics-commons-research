"""Combine new LP exclusions and three-point matrices with our December 3 candidates."""
import argparse
import json
from decimal import Decimal, ROUND_FLOOR
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.optimize import linprog


def lower_g(total, pairs):
    v = Decimal(str(total)) / Decimal(pairs)
    return str(v.quantize(Decimal('0.000000000001'),rounding=ROUND_FLOOR))


def exclude(n, lower, upper, threshold=None, degree=5):
    x = np.linspace(lower,upper,6001)
    if threshold is not None:
        x = np.unique(np.append(x,[threshold-1e-10,threshold]))
    pairs = n*(n-1)//2
    features = [legvander(x,degree)[:,1:]+1/(n-1)]
    if threshold is not None:
        features.append((x >= threshold).astype(float)-1/pairs)
    features.append(np.ones(len(x)))
    a = np.column_stack(features)
    c = np.zeros(a.shape[1])
    c[-1] = -1
    opt = linprog(c,A_ub=a,b_ub=(2-2*x)**(-.5),
                  bounds=[(0,3)]*(len(c)-1)+[(0,1)],method='highs')
    assert opt.success
    target = {9:25.761,10:32.718}[n]
    assert opt.x[-1]*pairs > target + .001
    result = {'name':'pair exclusion','type':'untyped','alpha':str(lower),'beta':str(upper),
              'lp':[f'{q:.9f}' for q in opt.x[:degree]],'F':[],'g':lower_g(target,pairs)}
    if threshold is not None:
        result.update(high_a=str(threshold),mu_high=f'{opt.x[degree]:.9f}')
    return result


def assemble(old_file, raw_files, targets, exclusions):
    proofs = []
    baseline = json.loads(old_file.read_text())['proofs']
    for path,total in zip(raw_files,targets):
        raw = json.loads(path.read_text())
        n = raw['n']
        old = next(p for p in baseline if p['N'] == n)
        base = raw['piece']
        base['g'] = lower_g(total,n*(n-1)//2)
        if n == 9:
            lower, high, previous = -.70, .59, .75
            min_max = .30
        else:
            lower, high, previous = -.72, .68, .8
            min_max = .36
        # The old far-tail piece covers M >= previous, regardless of the lower value.
        parts = [old['pieces'][-1], exclude(n, -1, previous, high,7 if n==9 else 5),
                 exclude(n,lower,high,degree=7),exclude(n,-1,min_max,degree=7),base]
        assert float(base['beta']) >= high
        base['beta'] = str(high)
        for record in exclusions:
            if record['n'] == n:
                part = record['piece'].copy()
                part['name'] = 'three-point exclusion'
                bound = {9:25.7600,10:32.7170}[n]
                part['g'] = lower_g(bound,n*(n-1)//2)
                parts.insert(-1,part)
        proofs.append({'N':n,'candidate':old['candidate'],'pieces':parts})
    return {'proofs':proofs}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('old',type=Path)
    parser.add_argument('out',type=Path)
    parser.add_argument('--raw',nargs='+',type=Path,required=True)
    parser.add_argument('--total',nargs='+',type=float,required=True)
    parser.add_argument('--exclude',nargs='*',type=Path,default=[])
    args = parser.parse_args()
    assert len(args.raw)==len(args.total)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    exclusions = [json.loads(path.read_text()) for path in args.exclude]
    args.out.write_text(json.dumps(assemble(args.old,args.raw,args.total,exclusions),indent=2)+'\n')
