"""End-to-end regressions using the adjacent check.py only."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check import setup, must
from itertools import combinations, combinations_with_replacement, product
from functools import lru_cache

def coefficients(n):
    mon,odd,_,delta,polys=setup(4,n,True)
    tests={}
    for r in [mon([])]+polys(5):
        if sum(r)<=bin(odd(r)).count("1")//2+3:
            tests.setdefault(odd(r),set()).add(r)
    count=0
    for a,b in combinations_with_replacement(polys(3),2):
        for r in tests[odd(a)^odd(b)]:
            must(delta(a,b,r)>=0)
            count+=1
    print("four sites, n =",n,"coefficients through k+3",count)

def minimal(n):
    m=5
    E=list(combinations(range(m),2))
    mon,odd,_,delta,_=setup(m,n,True)
    # Include all interaction vectors on five labelled sites with entries 0,1,2.
    # The three terminal arrangements represent all pairs up to permutation.
    by={}
    for r in product(range(3),repeat=len(E)):
        by.setdefault(odd(r),[]).append(r)
    a=(0,1)
    for b in [a,(1,2),(2,3)]:
        @lru_cache(None)
        def mixed(mask):
            # An alternative path from the first endpoint of a to the second
            # must use the specially designated copy b.
            G=[(x,y,False) for j,(x,y) in enumerate(E) if mask>>j&1]
            G.append((*b,True))
            def visit(i,seen,took):
                if i==a[1]:
                    return took
                for x,y,tag in G:
                    if i in (x,y):
                        z=x+y-i
                        if z not in seen and visit(z,seen|{z},took or tag):
                            return True
                return False
            return visit(a[0],{a[0]},False)
        counts=[]
        for p,q in product([1,2],repeat=2):
            mask=odd(mon([a]*p+[b]*q))
            found=[]
            for r in sorted(by[mask],key=sum):
                if not mixed(sum((u!=0)<<j for j,u in enumerate(r))):
                    continue
                if any(all(u>=v for u,v in zip(r,h)) for h in found):
                    continue
                found.append(r)
                for i,j in [(p,q),(p+2,q+2),(p,q+4)]:
                    must(delta(mon([a]*i),mon([b]*j),r)>0)
            must(found)
            counts.append(len(found))
        print("five sites, n =",n,"marks",a,b,"minimal OO, OE, EO, EE",counts)

def transfers(n):
    mon,_,_,delta,_=setup(6,n,True)
    from fractions import Fraction as F
    mu=F(1,n)
    L=F(2,n*(n+2))
    g=L**2*(F(1,2)-mu)
    h=(F(3,n*(n+2))-mu**2)*mu
    for i in [1,2,3,4]:
        # Transfer from (0,1) to (2,3) against a bond power (4,5).
        for E in [[(2,4),(3,5)],[(2,4)]*2+[(3,5)]*2,[(2,3),(4,5)]]:
            B=mon([(4,5)]*i)
            t=delta(mon([(2,3)]*2),B,mon(E))
            q=delta(mon([(2,3)]),B,mon(E))
            must(delta(mon([(0,1)]*2),B,mon(E+[(0,2),(0,3),(1,2),(1,3)]))==g*t)
            must(delta(mon([(0,1)]*2),B,mon(E+[(0,2),(0,1),(1,3)]))==h*q)
            must(delta(mon([(0,3)]*2),B,mon(E+[(0,2),(0,2)]))==L*t)
    print("six sites, n =",n,"36 transfer comparisons passed")

if __name__=="__main__":
    for n in (3,5):
        coefficients(n)
        minimal(n)
        transfers(n)
