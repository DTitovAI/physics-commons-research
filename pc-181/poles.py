"""Solve the cut equations over Q and test every candidate common pole subset.

The cut map is imported from an authorized original verifier supplied via its
path. Only the solver, solution vectors, and exact rank witnesses are distributed.
"""
import argparse
import importlib.util
import json
import math
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from collections import defaultdict
from flint import fmpq


def load_map(path):
    spec=importlib.util.spec_from_file_location('cut_equation',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def add_multiple(row,other,coef):
    for k,v in other.items():
        val=row.get(k,0)+coef*v
        if val:
            row[k]=val
        else:
            row.pop(k,None)


def solve_rows(matrix,target,unknowns):
    pivots={}
    ranks=[]
    obstruction=None
    keys=sorted(matrix.keys()|target.keys(),key=lambda r:(len(matrix.get(r,{})),r))
    for index,rowkey in enumerate(keys):
        v=dict(matrix.get(rowkey,{}))
        w={rowkey:fmpq(1)}
        h=target.get(rowkey,0)
        while v:
            k=min(v)
            z=v[k]
            if k not in pivots:
                pivots[k]=({j:val/z for j,val in v.items()},{j:val/z for j,val in w.items()},h/z)
                ranks.append(rowkey)
                break
            r,u,t=pivots[k]
            add_multiple(v,r,-z)
            add_multiple(w,u,-z)
            h-=z*t
        else:
            if h and (obstruction is None or len(w)<len(obstruction)):
                obstruction={i:t/h for i,t in w.items()}
    if obstruction is not None:
        return len(pivots),None,obstruction
    coeffs={}
    for k in sorted(pivots,reverse=True):
        row,_,t=pivots[k]
        val=t-sum(row.get(j,0)*v for j,v in coeffs.items())
        if val:
            coeffs[k]=val
    return len(pivots),coeffs,None


def table(m,columns):
    labels={t:i for i,t in enumerate(m.polar_exponents())}
    key=lambda e:(labels[e[5:]],e[:5])
    target={key(e):fmpq(int(v.numerator),int(v.denominator)) for e,v in m.fourfold_residual().items()}
    rows=defaultdict(dict)
    for k,col in enumerate(columns):
        for e,v in col.items():
            rows[key(e)][k]=fmpq(int(v.numerator),int(v.denominator))
    return rows,target


def entries(values):
    return [[t,list(p),int(v.numerator),int(v.denominator)] for (t,p),v in sorted(values.items())]


def run(verifier):
    m=load_map(verifier)
    raw=dict(m.cut_columns())
    order=list(raw)
    base=[m.a,m.b,m.c,m.SUM_CHANNEL]
    labels='abcS'
    results=[]
    all_solutions=[]
    for d in (1,2,3,4):
        for picked in combinations(range(4),d):
            multiplier=math.prod(base[i] for i in range(4) if i not in picked)
            representation=[]
            for t in range(9):
                for p in m.compositions(d-1):
                    mon=multiplier*math.prod(v**i for v,i in zip(base[:3]+[m.x,m.y],p))
                    representation.append({(t,e[:5]):fmpq(int(v.numerator),int(v.denominator))
                                          for e,v in mon.items()})
            mathcols=[sum((raw[key]*m.QQ(int(value.numerator),int(value.denominator)) for key,value in col.items()),m.R.zero)
                      for col in representation]
            rows,target=table(m,mathcols)
            rank,sol,dual=solve_rows(rows,target,len(representation))
            assert (sol is None)!=(dual is None)
            out={'poles':''.join(labels[i] for i in picked),'rank':rank,'raw_unknowns':len(representation)}
            if sol is None:
                assert all(sum(dual.get(row,0)*v for row,v in ((r,rv[k]) for r,rv in rows.items() if k in rv))==0
                           for k in range(len(representation)))
                assert sum(dual.get(r,0)*v for r,v in target.items())==1
                out.update(feasible=False,witness=entries(dual))
            else:
                expanded={}
                for k,v in sol.items():
                    add_multiple(expanded,representation[k],v)
                assert all(sum(sol.get(k,0)*v for k,v in row.items())==target.get(r,0)
                           for r,row in rows.items())
                assert all(r in rows for r in target)
                out.update(feasible=True,seed=entries(expanded))
                all_solutions.append((d,len(expanded),out['poles'],out['seed']))
            results.append(out)
            print(out['poles'],rank,len(representation),'feasible',sol is not None,'certificate terms',len(out.get('witness',out.get('seed',[]))),flush=True)
    if all_solutions:
        seed=min(all_solutions)[-1]
        chosen={'kind':'completion','terms':seed}
    else:
        chosen={'kind':'obstruction','terms':results[-1]['witness']}
    dest=Path(__file__).resolve().parent
    (dest/'submission').mkdir(exist_ok=True)
    (dest/'submission/numerators.json').write_text(json.dumps(chosen,indent=2)+'\n')
    (dest/'pole-classification.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('verifier',type=Path)
    run(ap.parse_args().verifier)
