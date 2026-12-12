"""Rational tests for the matched laws, pressure projection and finite cells.
Only the standard library is used. No continuum theorem is verified here.
"""
from fractions import Fraction as F
from collections import defaultdict
from math import comb, factorial
from itertools import product

if not __debug__:
    raise SystemExit("assertions required")


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def mult(a,b):
    out=defaultdict(F)
    for p,x in a.items():
        for q,y in b.items():
            out[add(p,q)]+=x*y
    return out


def trig_check(scales,sigma,s,r):
    """All Fourier convolutions. Horizontal coefficients are -i times reals.
    Here the amplitude at frequency n is its listed rational weight.
    """
    signs=(-1,1)
    b=[defaultdict(F),defaultdict(F)]
    w=defaultdict(F)
    cy={(0,j):F(1,2) for j in signs}
    sy={(0,j):F(j,2) for j in signs}
    for j in signs:
        w[0,j]=F(sigma,2)
    for n,z in scales:
        for j in signs:
            b[0][0,j*n]+=j*r*z/2
            b[1][j*n,0]+=j*r*z/2
            for i in signs:
                w[i*n,j*(n-1)]+=s*z/8
                w[i*n,j*(n+1)]-=s*z/8
    # Material acceleration of b: longitudinal part of (b.grad)b at time zero.
    adv=[defaultdict(F),defaultdict(F)]
    for i,j in product(range(2),repeat=2):
        for p,x in b[i].items():
            for q,y in b[j].items():
                adv[j][add(p,q)]+=q[i]*x*y
    g={}
    for k in set(adv[0])|set(adv[1]):
        kk=sum(x*x for x in k)
        if kk:
            g[k]=sum(k[i]*adv[i][k] for i in (0,1))*k[1]/kk
    for k in ((0,1),(0,-1),(1,0),(-1,0)):
        assert all(f.get(k,0)==0 for f in adv)
        # The passive vertical component also has zero first derivative here.
        assert sum(k[i]*mult(w,b[i]).get(k,0) for i in range(2))==0
    h=mult(cy,mult(b[1],b[1]))
    for k,x in mult(sy,g).items():
        h[k]+=x
    return sigma*mult(w,h)[0,0]


def two_laws():
    def expectation(p,ex):
        i,j,k=ex
        return sum(F(u**i*v**j*(w*int(u*v==p))**k,8)
                   for u,v,w in product([-1,1],repeat=3))
    for d in range(5):
        for i in range(d+1):
            for j in range(d+1-i):
                e=(i,j,d-i-j)
                gap=expectation(1,e)-expectation(-1,e)
                assert gap==int(e==(1,1,2))
    print("Three-sign laws match to order three. Only sigma*s*r^2 differs at order four.")
    for scales in ([(8,F(1,2))],[(8,F(1,2)),(64,F(1,4)),(512,F(1,8))],
                   [(8,F(1,3)),(16,F(2,7)),(32,F(1,6)),(64,F(3,19))]):
        delta=F(0)
        for u,v,w in product([-1,1],repeat=3):
            delta+=(trig_check(scales,u,v,w*int(u*v==1))-
                    trig_check(scales,u,v,w*int(u*v==-1)))/8
        assert delta==-sum(n*z**3 for n,z in scales)/8
        print("Pressure-projected quartic difference", [n for n,z in scales],delta)


def mark(L,power):
    return sum(F((-1)**j*comb(L,j),2**L)*F(2*j-L,L)**power
               for j in range(L+1))


def step(a,z):
    # D_z = sin(Y) d_X + sin(X) (d_Y + i z), in complex exponentials
    b=defaultdict(F)
    for (i,j),v in a.items():
        b[i,j+1]+=i*v/2
        b[i,j-1]-=i*v/2
        b[i+1,j]+=(j+z)*v/2
        b[i-1,j]-=(j+z)*v/2
    return {k:x for k,x in b.items() if x}


def transport(a,z,L):
    ret=[a]
    for k in range(1,L+1):
        ret.append({p:-x/k for p,x in step(ret[-1],z).items()})
    return ret


def coeff(z,L):
    # Real Fourier arrays for the complex envelopes multiplying exp(i*y).
    # The second starts with -i*sin(Y)*cos(X).
    c=transport({(0,0):F(1)},z,L)
    d=transport({(i,j):F(-j,4) for i,j in product((-1,1),repeat=2)},z,L)
    def avg(v):
        return v.get((0,0),F(0))
    def flux(v):
        return (v.get((1,0),F(0))-v.get((-1,0),F(0)))/2
    # Direct input via the +/-1 sidebands, after removing the carrier shift z.
    J=sum(avg(c[j])*flux(d[L-1-j])+avg(d[j])*flux(c[L-1-j]) for j in range(L))
    # Independent check by differentiating the squared mean.
    E=sum(avg(c[j])*avg(d[L-j]) for j in range(L+1))
    assert z*J==L*E
    return J


def cells():
    for L in range(4,15,2):
        assert all(mark(L,k)==0 for k in range(L))
        assert mark(L,L)==F(factorial(L),L**L)
        x={(1,0):F(-1,2),(-1,0):F(1,2)} # -i*sin(X)
        for _ in range(L//2):
            x=step(x,F(0))
        norm2=sum(v*v for v in x.values())
        J0=coeff(F(0),L)
        assert norm2>0 and J0==(-1)**(L//2)*norm2/factorial(L-1)
        J8=coeff(F(1,8),L)
        J64=coeff(F(1,64),L)
        assert J0*J8>0 and J0*J64>0
        # At h=1/3, n=8 and A=B=C=rho=1 the prefactor is 4^(L-2).
        print("L",L,"limit",J0,"n=8",J8,"n=64",J64,
              "full coefficient at n=8",4**(L-2)*mark(L,L)*J8)
        if L==4:
            # J is an even polynomial of degree <= 3 since one factor is a
            # single derivative test and there are only L-1 transports.
            coef=coeff(F(1),4)-J0
            for z in (F(-1),F(0),F(1),F(2),F(1,8),F(1,64)):
                assert coeff(z,4)==J0+coef*z*z
            print("L=4 cell polynomial",J0,"+",coef,"* z^2")


if __name__=="__main__":
    two_laws()
    cells()
    print("Exact checks passed.")
