"""Exact checks using repeated-row permanents and rational Sturm counts."""

from itertools import combinations_with_replacement, permutations, combinations
from math import factorial
from random import Random
import json
import sympy as s
from verify import make_circuit


def permanent_test():
    u=make_circuit()
    accepted=[]
    total=0
    for rows in combinations_with_replacement(range(5),4):
        # Permute input columns independently of the creation-polynomial recursion.
        amp=sum(s.prod(u[row,col] for row,col in zip(rows,cols)) for cols in permutations(range(4)))
        amp=s.simplify(s.expand(amp))
        p=s.simplify(amp*s.conjugate(amp)/s.prod(factorial(rows.count(j)) for j in range(5)))
        total+=p
        if rows.count(4)==2 and p:
            accepted.append((rows,amp,p))
    assert total==1 and len(accepted)==2
    assert accepted[0][1:]==accepted[1][1:] and accepted[0][2]==s.Rational(1,18)
    return {"patterns":70,"total":"1","successful_components":2,"success":"1/9"}


def inertia_samples():
    rng=Random(91004)
    samples=0
    x=s.symbols("x")
    while samples<128:
        v=s.Matrix([s.Rational(rng.randint(1,15),21) for _ in range(4)])
        if v.dot(v)>=1:
            continue
        m=s.zeros(4)
        for i,j in combinations(range(4),2):
            k,l=[p for p in range(4) if p not in (i,j)]
            m[i,j]=m[j,i]=v[k]*v[l]
        # Similar to the real symmetric compressed matrix B, without radicals.
        char=s.Poly((m*(s.eye(4)-v*v.T)).charpoly(x).as_expr(),x)
        edge=s.Rational(1,6)
        assert char.eval(-edge)*char.eval(edge)!=0
        assert char.count_roots(-edge,edge)>0
        samples+=1
    return samples


if __name__=="__main__":
    print(json.dumps({"independent_permanents":permanent_test(),
                      "rational_herald_rows_with_interior_root":inertia_samples()},indent=2))
