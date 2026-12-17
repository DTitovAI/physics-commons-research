"""Deterministic unit tests for finite Fourier and stationary-bound algebra."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from random import Random

def patch(n):
    m = isqrt(isqrt(n))
    v = F(2*m*(m+1),3*n*n)
    beta = v/F(2*n-1,n*n)
    assert 0 < beta < 1
    weights = {}
    for center,prob in [(n,1-beta),(n-1,beta)]:
        for i,j in product(range(-m,m+1),repeat=2):
            k = center+i,j
            weights[k] = weights.get(k,0) + prob/(2*m+1)**2
    assert (0,0) not in weights and sum(weights.values())==1
    assert max(weights.values())<=F(1,(2*m+1)**2)
    assert sum((i*i+j*j)*w for (i,j),w in weights.items())==n*n
    s=sum(((i-n)**2+j*j)*w for (i,j),w in weights.items())/(n*n)
    assert s==v+beta/(n*n)
    eps=F(1,n**14)
    cost=(1-eps)*s+2*eps
    # The full background enters only through its exact mean and second moment.
    bound=2*(n*cost+F(2,n**10))/16
    print(n, len(weights), '%.8g'%max(weights.values()), '%.9g'%bound)

def fourier(seed):
    r=Random(seed)
    lattice=list(product(range(-2,3),repeat=2))
    u={k:complex(r.randint(-2,2),r.randint(-2,2)) for k in lattice}
    cube={k:0j for k in lattice}
    for a,b,c in product(lattice, repeat=3):
        k=(a[0]-b[0]+c[0],a[1]-b[1]+c[1])
        if k in cube:
            cube[k]+=u[a]*u[b].conjugate()*u[c]
    # Use integers so complex arithmetic here is exact in binary64.
    def lap(k):
        return k[0]**2+k[1]**2
    du={k:-1j*(lap(k)*u[k]+cube[k]) for k in lattice}
    for weight in [lambda k:1,lambda k:k[0],lambda k:k[1]]:
        assert sum(weight(k)*(u[k].conjugate()*du[k]).real for k in lattice)==0
    for q in [(0,0),(1,0),(1,-2)]:
        grad={k:((k[0]-q[0])**2+(k[1]-q[1])**2)*u[k]+cube[k] for k in lattice}
        assert sum((grad[k].conjugate()*du[k]).real for k in lattice)==0
    # Trace of the quartic Hessian on a complex plane wave noise pair.
    for k in lattice:
        a,b=u[k].real,u[k].imag
        c,d=u[-k[0],-k[1]].real,u[-k[0],-k[1]].imag
        f=lambda v,w:(a*a+b*b)*(v*v+w*w)+2*(a*v+b*w)**2
        assert f(c,d)+f(-d,c)==4*(a*a+b*b)*(c*c+d*d)

def mean_test():
    # Linearization of |u|^2 u about e_q, projected onto mode zero.
    for c in [1+0j,1j,2-3j]:
        u={1:1+0j,2:c}
        constant=sum(u[i]*u[j].conjugate()*u[k] for i,j,k in product(u,repeat=3) if i-j+k==0)
        assert constant==c.conjugate()
    # Power count for the terminal control of the linearized triangular system.
    assert F(15,4)-1>F(-1,2) and F(-1,4)>F(-1,2)

print('n, patch modes, largest pre-tail atom, upper bound on S(2)')
for n in [16,17,81,256,4096,65536,1048576]:
    patch(n)
for seed in range(12):
    fourier(seed)
mean_test()
print('PASS: exact patch moments, finite Galerkin invariants, quartic trace and actuator.')
print('No stationary distribution or continuum uniqueness is tested numerically.')
