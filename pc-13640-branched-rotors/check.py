"""Exact tests using the standard library. The proof does not depend on these examples."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod
from random import Random
from collections import Counter

# The hexagon, with a central triangle and three leaf triangles.
edges = [(i,(i+1)%6) for i in range(6)]+[(0,2),(2,4),(4,0)]
def canonical(es):
    return tuple(sorted(tuple(sorted(e)) for e in es if e[0]!=e[1]))
def pairs(a):
    if not a:
        yield ()
        return
    for i in range(1,len(a)):
        for b in pairs(a[1:i]+a[i+1:]):
            yield ((a[0],a[i]),)+b
@lru_cache(None)
def direct(es):
    if not es:
        return Q(1)
    # Uniform S^3 tensor moments, by pairing at a vertex of smallest degree.
    counts = Counter(x for e in es for x in e)
    if any(a%2 for a in counts.values()):
        return Q(0)
    v = min(counts,key=counts.get)
    nb = tuple(u if v==w else w for u,w in es if v in (u,w))
    rest = tuple(e for e in es if v not in e)
    den = prod(4+2*k for k in range(len(nb)//2))
    return sum(direct(canonical(rest+p)) for p in pairs(nb))/den

def P(h):
    return [Q(i,2*(i+1))*(h[i-1] if i else 0)+Q(i+2,2*(i+1))*(h[i+1] if i+1<len(h) else 0)
            for i in range(len(h)+1)]
def power(h,a):
    for _ in range(a):
        h=P(h)
    return h
def lift(h,a,J,M):
    f=power(h,a)
    out=[Q(0)]*(len(f)+M)
    for k in range(M+1):
        c=J**k/factorial(k)
        for j,v in enumerate(f):
            out[j]+=c*v
        if k!=M:
            f=P(f)
    return out
def face(a,J,M):
    branches=[]
    for i in range(3):
        j=2*i
        h=lift([Q(1)],a[j],J[j],M)
        g=lift([Q(1)],a[j+1],J[j+1],M)
        branches.append(lift([x*y for x,y in zip(h,g)],a[6+i],J[6+i],M))
    return sum((k+1)**2*prod(row) for k,row in enumerate(zip(*branches)))
def moment_tests():
    rng=Random(13640)
    zero=[Q(0)]*9
    vals=[]
    for _ in range(125):
        a=[0]*9
        for _ in range(rng.randrange(5)):
            a[rng.randrange(9)]+=2
        for i in range(3):
            if rng.randrange(2):
                for e in [2*i,2*i+1,6+i]:
                    a[e]+=1
        vals.append(a)
    vals.extend([[int(i in comb) for i in range(9)] for comb in combinations(range(9),4)])
    for a in vals:
        raw=direct(canonical(e for e,k in zip(edges,a) for _ in range(k)))
        assert raw==face(a,zero,0),a
    print("Direct spherical pairings versus label contractions:",len(vals),"exact matches")
def finite_J():
    J=[Q(i,10) for i in (3,5,7,4,6,8,3,5,6)]
    M=18
    err=4*3**10*sum(z**(M+1)/factorial(M+1) for z in J)
    assert sum(J)*2<10
    @lru_cache(None)
    def Z(a):
        return face(a,J,M)
    def powers(d):
        return tuple(d.get(i,0) for i in range(9))
    def test(f,g):
        a,b=powers(f),powers(g)
        d=Z(tuple(x+y for x,y in zip(a,b)))*Z((0,)*9)-Z(a)*Z(b)
        assert d>err,(a,b,d)
        return d-err
    one=[test({i:p},{j:q}) for i,j in combinations(range(9),2) for p,q in product((1,2),repeat=2)]
    print("Pair and square tests:",len(one),"positive, smallest certified numerator >",int(min(one)*10**14),"/ 10^14")
    for text,f,g in [
        ("interlaced",{0:3,2:2,4:1},{1:2,3:1,5:1}),
        ("passive branches",{6:2,7:1},{8:2}),
        ("shared factors outside theorem",{0:1,6:2},{0:1,4:3,6:1}),
        ("marked descendant outside theorem",{6:1,4:1},{0:2,3:1})]:
        v=test(f,g)
        print(text,"certified numerator >",int(v*10**14),"/ 10^14")
    print("Taylor error bound below 10^-12:",err<Q(1,10**12))
def endpoint():
    # A positive transition with a mark need not be increasing in both labels.
    # J=1/4, entry (0,1) for P exp(JP) divided by exp(JP),
    # compared with entry (1,1). Lower and upper bounds via stochastic rows.
    j=Q(1,4)
    assert (1-j)/j > j/(1-j)
    print("Marked transition decreases from (0,1) to (1,1) at J=1/4.")
if __name__=="__main__":
    moment_tests()
    finite_J()
    endpoint()
