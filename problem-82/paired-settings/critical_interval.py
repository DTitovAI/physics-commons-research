"""Certify a continuous interval of exact critical efficiencies via Bernstein controls."""
import argparse
from fractions import Fraction as F
from functools import lru_cache
import gzip
from itertools import product
import json
from math import comb
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

from certificate import norm
from paired_heralds import certify, layout, simplex_strings, target_tables
from search import form_for_strings

HERE = Path(__file__).resolve().parent
ONE = (F(1),)


def poly(terms):
    result = [F(0)]*(max(k for k,_ in terms)+1)
    for k, v in terms:
        result[k] += v
    while len(result)>1 and result[-1] == 0:
        result.pop()
    return tuple(result)


def mul(a, b):
    return poly([(i+j, x*y) for i,x in enumerate(a) for j,y in enumerate(b) if x and y]
                or [(0,0)])


def quotient(a, b):
    tmp = list(a)
    ans = [F(0)]*(len(a)-len(b)+1)
    for k in reversed(range(len(ans))):
        ans[k] = tmp[k+len(b)-1]/b[-1]
        for j,v in enumerate(b):
            tmp[j+k] -= ans[k]*v
    assert not any(tmp)
    return tuple(ans)


def numerator_curves(case,efficiency="ch"):
    az, bz = layout(F(1), case)
    powers = [0,1,2,2,2,2,0,0]
    nf = lambda z,e:poly([(0,1),(2*e,norm(z))])
    state, lossden = poly([(0,1),(4,1)]), poly([(0,3),(2,1)])
    eta, miss = poly([(0,2),(2,2)]), poly([(0,1),(2,-1)])
    rate = {"target":F(33,50),"twothirds":F(2,3)}.get(efficiency)
    if rate is not None:
        eta,miss = mul((rate,),lossden),mul((1-rate,),lossden)
    base = mul(state,mul(lossden,lossden))
    for slopes in (az, bz):
        for factor in sorted(set(nf(z,e) for z,e in zip(slopes,powers))):
            base = mul(base, factor)

    @lru_cache(None)
    def divide(den):
        return quotient(base,den)

    def make(num, den):
        return mul(num,divide(den))

    def single(z, e, extra_miss=False):
        num = mul(eta,poly([(2*e,norm(z)),(4,1)]))
        den = mul(lossden,mul(state,nf(z,e)))
        return make(mul(num,miss),mul(den,lossden)) if extra_miss else make(num,den)

    sm = make(miss,lossden)
    doublemiss = make(mul(miss,miss),mul(lossden,lossden))
    rows = [base]
    for z,e in zip(az,powers):
        rows += [single(z,e),sm]
    for w,f in zip(bz,powers):
        rows.append(single(w,f))
        for z,e in zip(az,powers):
            re = z[0]*w[0]-z[1]*w[1]
            amplitude = poly([(4,1),(2+e+f,2*re),(2*(e+f),norm(z)*norm(w))])
            rows += [make(mul(mul(eta,eta),amplitude),
                          mul(mul(lossden,lossden),mul(state,mul(nf(z,e),nf(w,f))))),
                     single(w,f,True)]
        rows.append(sm)
        for z,e in zip(az,powers):
            rows += [single(z,e,True),doublemiss]
    for h in (F(0),F(1,8),F(1,3)):
        a,b = layout(h,case)
        value = rate if rate is not None else 2*(1+h*h)/(3+h*h)
        _, exact = target_tables(h,a,b,value)
        evaluated = [sum(v*h**i for i,v in enumerate(row)) for row in rows]
        assert evaluated == [evaluated[0]*v for v in exact]
    return rows


def controls(case, low, high, efficiency="ch"):
    curves = numerator_curves(case,efficiency)
    degree = len(curves[0])-1
    # Convert powers of h to Bernstein coefficients on [low,high].
    # The corresponding matrix also handles intervals not starting at zero.
    factors = [[sum(F(comb(j,l)*comb(k,l),comb(degree,l)) *
                    low**(j-l)*(high-low)**l for l in range(min(j,k)+1))
                for j in range(degree+1)] for k in range(degree+1)]
    out = []
    for row in factors:
        vals = [sum(v*row[j] for j,v in enumerate(c)) for c in curves]
        assert vals[0] > 0
        out.append([v/vals[0] for v in vals])
    return out


def pair_tables(moments):
    pairs = []
    for x in range(8):
        a = dict(zip([0,2],moments[1+2*x:3+2*x]))
        a[1] = 1-a[0]-a[2]
        column = []
        for y in range(8):
            b = {k:moments[(1+2*y+i)*17] for i,k in enumerate((0,2))}
            b[1] = 1-b[0]-b[2]
            p = [[F(0) for _ in range(3)] for _ in range(3)]
            for i,v in enumerate((0,2)):
                for j,u in enumerate((0,2)):
                    p[u][v] = moments[(1+2*y+i)*17+1+2*x+j]
            for k in (0,2):
                p[k][1] = a[k]-p[k][0]-p[k][2]
                p[1][k] = b[k]-p[0][k]-p[2][k]
            p[1][1] = a[1]-p[1][0]-p[1][2]
            assert all(sum(p[k]) == a[k] and sum(row[k] for row in p) == b[k] for k in range(3))
            column.append(p)
        pairs.append(column)
    return pairs


@lru_cache(None)
def restricted(fraction):
    strings = np.asarray(list(product(range(3),repeat=8)),dtype=np.int8)
    rng = np.random.default_rng(4110)
    block = strings[:,:6]
    keep = ((block == 0).sum(1) == 0) | ((block == 1).sum(1) == 0)
    strings = strings[keep | (rng.random(len(strings)) < fraction)]
    eq,ub = form_for_strings(strings,8)
    return strings,eq,ub


def solve(moments,folder,index):
    pairs = pair_tables(moments)
    if min(t for r in pairs for p in r for s in p for t in s) < 0:
        return None, "negative control probability"
    other = [p for s in ("-66","-2_3") for p in
             folder.with_name(folder.name.removesuffix("-66").removesuffix("-2_3")+s).glob("point-*.json.gz")]
    sources = sorted(set(folder.glob("point-*.json.gz")) | set(other),
                     key=lambda p:abs(int(p.name.split("-")[1][:2])-index))
    pool=set()
    for path in sources[:8]:
        try:
            with gzip.open(path,"rt") as f:
                rows=json.load(f)
        except (EOFError,OSError,json.JSONDecodeError):
            continue
        pool.update((tuple(map(int,a)),tuple(map(int,b))) for a,b,_ in rows)
    if pool:
        try:
            return certify(sorted(pool),pairs,moments),"exact"
        except (AssertionError,StopIteration,ValueError,ZeroDivisionError):
            pass
    from face_solver import exact_on_face
    face_records = exact_on_face(pairs,moments)
    if face_records:
        return face_records, "exact"
    target = np.asarray(list(map(float,moments)))
    scale = 1/np.maximum(abs(target),1.e-7)
    for fraction in [.055,.19,.5]:
        strings,eq,ub = restricted(fraction)
        sol = linprog(np.zeros(eq.shape[1]),A_eq=eq.multiply(scale[:,None]),
                      b_eq=target*scale,A_ub=ub,b_ub=np.zeros(ub.shape[0]),
                      method="highs",options={"primal_feasibility_tolerance":1.e-9,
                                              "dual_feasibility_tolerance":1.e-9,
                                              "time_limit":100})
        if sol.success:
            try:
                records = certify(simplex_strings(strings,sol.x,8),pairs,moments)
            except (AssertionError, StopIteration, ValueError, ZeroDivisionError):
                continue
            return records, "exact"
    return None,"no exact decomposition recovered"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=["xy","complex","real"])
    parser.add_argument("high",type=F)
    parser.add_argument("--low",type=F,default=F(0))
    parser.add_argument("--indices",nargs="+",type=int)
    parser.add_argument("--efficiency",choices=["ch","target","twothirds"],default="ch")
    args = parser.parse_args()
    cases = controls(args.case,args.low,args.high,args.efficiency)
    tag = "-".join(str(x).replace("/","_") for x in (args.case,args.low,args.high))
    suffix = {"ch":"","target":"-66","twothirds":"-2_3"}[args.efficiency]
    folder = HERE/f"bernstein-{tag}{suffix}"
    folder.mkdir(exist_ok=True)
    for k in (args.indices if args.indices is not None else range(len(cases))):
        path = folder/f"point-{k:02}.json.gz"
        if path.exists():
            continue
        records, status = solve(cases[k],folder,k)
        print(k,len(cases)-1,status,len(records) if records else 0,flush=True)
        if records is None:
            break
        temporary=path.with_suffix(".partial")
        with gzip.open(temporary,"wt") as out:
            json.dump(records,out,separators=(",",":"))
        temporary.replace(path)


if __name__ == "__main__":
    main()
