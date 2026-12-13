"""Independent algebra test of the carrier and sharp radial cutoff in (27).
Expand exp(-i b sin(m.X)) through order eight in b, using real
Laurent coefficients. Include both signs of the carrier cosine.
No integration of Navier-Stokes or claim of formal PDE verification.
"""
from fractions import Fraction as F
from math import comb, factorial
from collections import defaultdict
assert __debug__
order=8
def pair(a,b):
    return tuple(x+y for x,y in zip(a,b))
def square(p):
    return sum(x*x for x in p)
def damped_carrier(N):
    k=(0,0,N)
    m=(1,1,-1)
    v=defaultdict(lambda:[F(0)]*(order+1))
    for s in (-1,1):
        for r in range(order+1):
            for j in range(r+1):
                # (-s)^r (z-z^-1)^r/2^r, z=exp(i m.X).
                p=pair(tuple(x*s for x in k),tuple(x*(r-2*j) for x in m))
                v[p][r]+=F((-s)**r*(-1)**j*comb(r,j),2**(r+1)*factorial(r))
    energies={}
    for p,u in v.items():
        assert v[tuple(-x for x in p)]==u
        energies[p]=[sum(u[j]*u[q-j] for j in range(q+1))/2 for q in range(order+1)]
    def aggregate(weight):
        return [sum(weight(p)*e[q] for p,e in energies.items()) for q in range(order+1)]
    total=aggregate(lambda p:1)
    ball=aggregate(lambda p:int(square(p)<=N*N))
    core=aggregate(lambda p:int(square(p)==N*N))
    viscous=aggregate(lambda p:F(square(p),N*N)*int(square(p)<=N*N))
    assert total==[F(1,4)]+[0]*order
    assert core[:4]==[F(1,4),0,-F(1,8),0]
    assert ball[:4]==[F(1,4),0,-F(1,16),0]
    assert viscous[2]-ball[2]==F(3-2*N,16*N*N)
    assert all(2*ball[q]==total[q]+core[q] for q in range(order+1))
    return ball[2],core[2]
cases=list(range(16,81))+[101,997,8192,10**6+3]
for n in cases:
    b,c=damped_carrier(n)
print('Exact shell tests, both carrier signs through degree eight:',len(cases))
print('Quadratic changes in ball and carrier-pair energy:',b,c)


# Independent exact checks of (28)-(29).
P={-1:F(1,2),1:F(1,2)}
Q={-2:F(1,8),0:F(3,4),2:F(1,8)}
def moment(law,p):
    return sum(w*s**p for s,w in law.items())
assert [moment(P,p) for p in range(4)]==[moment(Q,p) for p in range(4)]==[1,0,1,0]
assert moment(Q,4)-moment(P,4)==3
for x in map(lambda i:F(i,100),range(-100,101)):
    assert F(3,4)+(2*x*x-1)/4-x==(1-x)**2/2
for n in [8,9,21,100,1024]:
    a=F(1,4)
    h=F(2,n)
    for p in range(81):
        f=lambda law:sum(w*(a+h*s/2)**p for s,w in law.items())
        err=abs(f(P)-f(Q))
        poly=2*sum(comb(p,l)*a**(p-l)*h**l for l in range(4,p+1))
        assert err<=poly<=2*h**4/(1-a-h)**5
print('Two shear laws: matched orders 0-3, 201 phase identities, 405 moment-error tests.')
