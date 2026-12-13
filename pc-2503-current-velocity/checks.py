"""Exact rational spectral tests. No transport data files required."""
from fractions import Fraction as F
from math import comb
from random import Random
assert __debug__

def m_at(links, y):
    # Constant unit tail. Write s=1/y-y so that the positive tail value is y.
    s = 1/y-y
    z = y
    assert (s+z)*z == 1
    for a in reversed(links):
        z = 1/(s+a*a*z)
    return z

def cuts(links):
    # Even number of modified links followed by the unit chain.
    assert len(links)%2 == 0
    w, x, M = F(1), F(0), F(1)
    for a,b in zip(links[::2],links[1::2]):
        x += 1/(a*a*w)
        w *= (a/b)**2
        assert 1/(b*b*w) > 0
        M += w
        yield w,x,M

def ell_squared(links):
    t = list(cuts(links))
    # Thereafter x and M grow linearly, so their ratio is monotone or constant.
    return min([x/(M-1) for w,x,M in t]+[1/t[-1][0]**2 if t else F(1)])

def moments(links, degree):
    a = [F(0)]+list(links)+[F(1)]*(degree+2)
    p = [F(1)]+[F(0)]*(degree+1)
    out = [p[0]]
    for k in range(degree):
        p = [a[j]*p[j-1]+a[j+1]*p[j+1] for j in range(degree+1)]+[F(0)]
        out.append(p[0])
    return out

def recover(mom, n):
    # Monic orthogonalization independent of the input recurrence.
    def inner(p,q):
        return sum(v*w*mom[i+j] for i,v in enumerate(p) for j,w in enumerate(q))
    polys,norms = [],[]
    for k in range(n+1):
        v = [F(0)]*k+[F(1)]
        for p,h in zip(polys,norms):
            c = inner(v,p)/h
            for i,u in enumerate(p):
                v[i] -= c*u
        norms.append(inner(v,v))
        polys.append(v)
    return [norms[k+1]/norms[k] for k in range(n)]

r = Random(2503)
count = 0
nc = 0
for case in range(80):
    links = [F(r.randrange(1,9),r.randrange(1,9)) for _ in range(2*(case%6+1))]
    assert recover(moments(links,2*len(links)),len(links)) == [a*a for a in links]
    ell2 = ell_squared(links)
    dc = m_at(links,F(1))
    assert dc**2 >= ell2 > 0
    for y in (F(1,3),F(2,3),F(8,9),F(99,100),F(9999,10000)):
        s = 1/y-y
        m = m_at(links,y)
        assert (1/m-s)**2*ell2 <= 1 and 1/m >= s
        count += 1
        prev = F(1)
        for w,x,M in cuts(links+[F(1)]*8):
            assert 1/(s*prev+1/(s*x)) <= m <= 1/(s*M)+s*x
            prev = M
            nc += 1
print("Recovered all squared links in 80 rational moment tests.")
print("Envelope checks:", count, "paired cut checks:", nc)
for k in (1,2,10,1000):
    links = [F(k),F(k)]
    assert m_at(links,F(1)) == 1 and ell_squared(links) == F(1,k*k)
    print("paired K",k,"normalized DC",m_at(links,F(1)),"ell squared",ell_squared(links))

a = [F(1)]*8
b = [F(1)]*7+[F(1,10)]
ma, mb = moments(a,16), moments(b,16)
assert ma[:16] == mb[:16] and ma[16]-mb[16] == F(99,100)
assert m_at(a,F(1)) == 100*m_at(b,F(1))
print("Equal through degree 15, degree-16 difference",ma[16]-mb[16],
      "normalized DC",m_at(a,F(1)),m_at(b,F(1)))
assert all((2*k+1)*F(comb(2*k,k),4**k)**2 <= 1 for k in range(1,1001))
print("Linear-chain weight checks: 1000")
