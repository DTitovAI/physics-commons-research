"""Exact response matrices for pure and mixed correlated seeds, independent of the trace proof."""
from fractions import Fraction as Q
from random import Random
assert __debug__
rng=Random(91288)
def tr(a):return [list(v) for v in zip(*a)]
def eye(n):return [[Q(i==j) for j in range(n)] for i in range(n)]
def add(a,b):return [[x+y for x,y in zip(s,t)] for s,t in zip(a,b)]
def mul(a,b):
    bt=tr(b)
    return [[sum(x*y for x,y in zip(s,t)) for t in bt] for s in a]
def inverse(a):
    n=len(a)
    p=[v+r for v,r in zip(a,eye(n))]
    for i in range(n):
        assert p[i][i]>0
        p[i]=[x/p[i][i] for x in p[i]]
        for j in range(n):
            if j!=i:p[j]=[z-p[j][i]*x for x,z in zip(p[i],p[j])]
    return [r[n:] for r in p]
def pd(a):
    while a:
        if a[0][0]<=0:return False
        a=[[x-v[0]*y/a[0][0] for x,y in zip(v[1:],a[0][1:])] for v in a[1:]]
    return True
def symp(n):
    om=eye(2*n)
    for i in range(n):
        om[i][i]=om[n+i][n+i]=Q(0)
        om[i][i+n]=Q(1)
        om[i+n][i]=Q(-1)
    s=eye(2*n)
    for k in range(3):
        a=eye(2*n)
        for i in range(n):
            for j in range(i+1):
                a[i][n+j]=a[j][n+i]=Q(rng.randint(-9,9),4)
        s=mul(s,a if k%2 else tr(a))
    assert mul(mul(s,om),tr(s))==om
    return s
def compare(nu,m):
    n=len(nu)
    v=eye(2*n)
    for i in range(2*n):v[i][i]=nu[i%n]
    k=inverse(add(v,m))
    f=[[sum(k[p][q]**2 for p in (i,i+n) for q in (j,j+n))/2
        for j in range(n)] for i in range(n)]
    # A slightly smaller rational bound for these finite samples.
    cap=Q(1171572864,10**9)
    assert (4-cap)**2>8
    gap=[[-v for v in r] for r in f]
    for i,a in enumerate(nu):gap[i][i]+=cap/min(2*a**2,(1+a)**2)
    return pd(gap)
for n in [1,2,3,4,5,8]:
    for case in range(10):
        s=symp(n)
        m=mul(s,tr(s))
        if case%2:
            l=[[Q(rng.randint(-7,7),5) for _ in range(3)] for _ in range(2*n)]
            m=add(m,mul(l,tr(l)))
        nu=[rng.choice([Q(1),Q(24142135,10**7),Q(24142136,10**7),Q(7,4),Q(10**4)]) for _ in range(n)]
        assert compare(nu,m)
    print(n,'modes: 5 pure, 5 mixed, exact positive definite gaps for all response vectors')
assert not compare([Q(1)],[[Q(0),Q(0)],[Q(0),Q(0)]])
print('negative control: unphysical noiseless joint readout fails the comparison as expected')
