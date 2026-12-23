"""Finite part of the Sweep certificate. Python 3.9+, standard library."""
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial
from collections import Counter

def geometry():
    inc = {a for a in product(range(2),repeat=3) if any(a)}
    base = (0,0,0)
    def less(a,b):
        return a != b and all(x<=y for x,y in zip(a,b))
    faces = [(base,a,b) for a in inc for b in inc if less(a,b)]
    assert len(faces)==12
    def difference(a,b):
        return tuple(x-y for x,y in zip(a,b))
    def shifts(a,b):
        return {difference(i,j) for i in a for j in b}
    assert max(len(shifts(a,b)) for a in faces for b in faces)<=9
    def cone(S):
        J = tuple(map(max,zip(*S)))
        return {(base,v,J) for v in S if v!=J}
    num=0
    for r in (2,4,6):
        for A in combinations(sorted(inc),r):
            X=cone(A)
            assert X and X.issubset(faces)
            chain=Counter(e for f in X for e in combinations(f,2))
            bd={e for e,c in chain.items() if c%2}
            assert {y for x,y in bd if x==base} == set(A)
            assert tuple(map(max,zip(*(x for e in bd for x in e))))==tuple(map(max,zip(*A)))
            num+=1
    assert num==63
    assert all(cone(f[1:])=={f} for f in faces)
    print('anchors',len(faces),'local nonempty even patterns',num,'singleton check OK')

def K(s):
    if s==1:
        return 9
    return (6*s-1)**3-((6*s-7)**3 if s>2 else 0)

# Store nonnegative polynomial coefficients in units 1/D, always rounding down.
D=10**80
def advance(h,s):
    g=[0]*len(h)
    for n in range(s+1,len(h)):
        w=n*K(s)
        e=[D]+[0]*n
        for i in range(s,n+1):
            e[i]=w*sum(j*h[j]*e[i-j] for j in range(s,i+1))//(i*D)
        g[n]=e[n]//w
    return g

def radius():
    S=41
    h=[0,12*D//10000]+[0]*(S-2)
    x=F(5,4)
    b=x*F(12,10000)
    for s in range(1,S):
        u=K(s)*b
        assert 0<u<1
        factor=sum((-u)**j/factorial(j) for j in range(10))
        x=F((D*x*factor)//1,D)
        b=b-F((h[s]*x**s)//1,D)
        assert b>0 and x>1
        if s in (1,2,5,10,20,30,40):
            print('s',s+1,'floor(1e12 x)',int(x*10**12),'ceil(1e18 b)',-((-b*10**18)//1))
        h=advance(h,s)
    assert x>F(1147,1000)
    assert b<F(71,10**11)
    margin=2*(x-1)/(x+1)-F(4,S)-648*b*S**4/(S-1)
    print('floor(1e6 tail margin)',int(margin*10**6))
    assert margin>F(1,200)
    assert F(2*147,2147)-F(4,S)-648*F(71,10**11)*S**4/(S-1)>F(1,200)

from collections import defaultdict
from itertools import product, combinations
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))
def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def y(p):
    a,b,c=p
    return ((b+c)//2,(a+c)//2,(a+b)//2)
def ix(p):
    a,b,c=p
    return (b+c-a,a+c-b,a+b-c)
def wrap(p):
    return y(tuple(t%36 for t in ix(p)))
O=(0,0,0)
edges=set(product((-1,1),repeat=3))|{(x,0,0) for x in (-2,2)}|{(0,x,0) for x in (-2,2)}|{(0,0,x) for x in (-2,2)}
N={y(v) for v in edges}
types={tuple(sorted((O,x,z)))for x,z in combinations(N,2) if sub(z,x) in N and min(O,x,z)==O}
assert len(types)==12
def contact(a):
    return {tuple(add(sub(x,j),v)for v in b) for x in a for b in types for j in b}-{a}
def bd(f):
    return set(combinations(f,2))
def lift(p):
    return y(tuple((t+18)%36-18 for t in ix(p)))
def test(faces,periodic):
    project=wrap if periodic else lambda a:a
    s=set()
    lo=tuple(map(min,zip(*(x for f in faces for x in f))))
    hi=tuple(map(max,zip(*(x for f in faces for x in f))))
    assert max(sub(hi,lo))<=len(faces)
    for f in faces:
        s^=bd(tuple(map(project,f)))
    t=0
    while s:
        assert t<=3*len(faces)-2
        up=defaultdict(set)
        blocked=set()
        for a,b in s:
            up[a].add(lift(sub(b,a)) if periodic else sub(b,a))
            blocked.add(b)
        for a in up.keys()-blocked:
            vs=up[a]
            assert len(vs) in (2,4,6)
            j=tuple(map(max,zip(*vs)))
            for v in vs-{j}:
                s^=bd((a,project(add(a,v)),project(add(a,j))))
        t+=1
    return t
def triple_checks():
    counts=[0]*9
    for a in sorted(types):
        for b,c in combinations(sorted(contact(a)),2):
            tick=test((a,b,c),False)
            assert tick==test((a,b,c),True)
            counts[tick]+=1
    print('middle-rooted contact triples',sum(counts),'count by ticks',counts)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions must be enabled')
    geometry()
    radius()
    triple_checks()
    print('finite checks passed')
