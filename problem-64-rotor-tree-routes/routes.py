"""Exact finite transition laws plus a rigorous Taylor remainder, independently of the heat argument."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import factorial

assert __debug__
def norm(pairs):
    return tuple(sorted(tuple(sorted((a,b))) for a,b in pairs if a!=b))
def pairings(seq):
    if not seq:
        yield ()
        return
    for i in range(1,len(seq)):
        for rest in pairings(seq[1:i]+seq[i+1:]):
            yield ((seq[0],seq[i]),)+rest
def check(n,parent):
    size=len(parent)
    edges=list(range(1,size))
    m=20
    J={i:Q((i+2)%5+1,6) for i in edges}
    # Even Taylor truncation of exp(Jz) is positive. Integral of full density >=1.
    # Uniform error <= rem. L1 error of each normalized kernel <= 2*rem.
    rem=Q(1,factorial(m+1))*Q(m+2,m+1)
    bound=6*len(edges)*rem
    def polar(k):
        if k%2:return Q(0)
        y=Q(1)
        for r in range(0,k,2):
            y*=Q(r+1,n+r)
        return y
    @lru_cache(None)
    def raw(i,k):
        return sum(J[i]**r*polar(k+r)/factorial(r) for r in range(m+1))
    @lru_cache(None)
    def zpart(i,k,h):
        # E[z^k (1-z^2)^h] divided by the uniform transverse pairing denominator.
        if h==0:return raw(i,k)/raw(i,0)
        return (zpart(i,k,h-1)-zpart(i,k+2,h-1))/(n-1+2*(h-1))
    @lru_cache(None)
    def elim(i,obs):
        if not obs:return Q(1)
        assert i>0
        p=parent[i]
        others=[a for a,b in obs if b==i]
        fixed=tuple((a,b) for a,b in obs if b!=i)
        if not others:return elim(i-1,fixed)
        total=Q(0)
        for h in range(len(others)//2+1):
            coef=zpart(i,len(others)-2*h,h)
            for Jset in combinations(range(len(others)),2*h):
                main=fixed+tuple((p,a) for q,a in enumerate(others) if q not in Jset)
                for matched in pairings(tuple(others[q] for q in Jset)):
                    # Uniform transverse contractions give x_ab - x_pa*x_pb.
                    for mask in range(1<<h):
                        term=list(main)
                        sign=1
                        for r,(a,b) in enumerate(matched):
                            if (mask>>r)&1:
                                term.extend(((p,a),(p,b)))
                                sign=-sign
                            else:term.append((a,b))
                        total+=coef*sign*elim(i-1,norm(term))
        return total
    def path(i):
        P=set()
        while i:
            P.add(i)
            i=parent[i]
        return P
    def support(f):
        return set().union(*(path(a)^path(b) for a,b in f))
    atoms=list(combinations(range(size),2))
    tests=[(e,) for e in atoms]+list(combinations_with_replacement(atoms,2))
    means={f:elim(size-1,f) for f in tests}
    hits=[0,0]
    for f,g in combinations_with_replacement(tests,2):
        cov=elim(size-1,norm(f+g))-means[f]*means[g]
        if support(f)&support(g):
            assert cov>bound,(f,g,cov)
            hits[1]+=1
        else:
            assert cov==0,(f,g,cov)
            hits[0]+=1
    print("n",n,"parents",parent[1:],"disjoint (truncated zero), shared (strict with tail)",*hits)
    return hits
counts=[0,0]
for n in (3,4,7):
    for parent in ((0,0,1,2,3),(0,0,0,0,0),(0,0,1,1,2)):
        counts=[a+b for a,b in zip(counts,check(n,parent))]
print("Totals",*counts)
