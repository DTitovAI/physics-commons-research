"""Independent finite identities and counterchecks. Python 3.9+, standard library."""
from math import sqrt, exp, log, lgamma, pi, expm1, fsum
from fractions import Fraction as F
from random import Random
from collections import defaultdict

# Compare the regular part of the triangular periodic Green function with
# Z'(0) from Z(s)=6 a^(-s) zeta(s/2) L(s/2,chi_{-3}).
a=sqrt(2/sqrt(3))
norms=[a*a*(i*i+i*j+j*j) for i in range(-10,11) for j in range(-10,11) if i or j]
def theta_off(t):
    return fsum(exp(-t*r) for r in norms)
def A(t):
    if t<1:
        return pi/t*theta_off(pi*pi/t)-1
    return theta_off(t)-pi/t
def trapezoid(fun):
    return fsum(fun(exp(i/32)) for i in range(-1280,1281))/32
direct=0.5*trapezoid(lambda t:A(t)+exp(-t))
analytic=log(a)-0.5*log(2*pi)+0.5*log(3)-1.5*(lgamma(1/3)-lgamma(2/3))
assert abs(direct-analytic)<2e-11
assert abs(direct-analytic/2)>0.1
print('Green regular part versus independent full Epstein derivative: %.10f'%direct)
for d in (0.01,0.25,1,2,9,75):
    shifted=0.5*trapezoid(lambda t:A(t/d)+exp(-t))
    assert abs(shifted-direct+log(d)/2)<3e-11
    if d!=1:assert abs(shifted-direct-log(d)/2)>0.6
print('6 density dilations passed. The unordered factor and reversed entropy sign fail.')
# Gaussian overlap from independent 1D quadrature on each coordinate.
for t in (0.15,1,5):
    for x,y in [(0,0),(0.3,0.7),(-2,1)]:
        def component(z):
            eta=z*sqrt(t)/2
            return fsum(exp(-2*((i/60-eta)**2+(i/60+eta)**2)) for i in range(-480,481))/60
        actual=(4/pi)*component(x)*component(y)
        assert abs(actual-exp(-t*(x*x+y*y)))<1e-12
print('9 Gaussian convolution checks passed')
# Exact finite version of the acceptance/replacement kernel with arbitrary dependence.
rng=Random(9153)
for cells in range(2,15):
    u=F(1,cells)
    for _ in range(11):
        v=[rng.randrange(16) for j in range(cells)]
        if sum(v)==0:v[0]=1
        p=[F(x,sum(v)) for x in v]
        tail=[max(x-u,0) for x in p]
        b=sum(tail)
        def K(i,j):
            a=min(1,p[i]/u)
            return a*(i==j)+((1-a)*tail[j]/b if b else 0)
        for i in range(cells):
            assert sum(K(i,j) for j in range(cells))==1
        for j in range(cells):
            assert sum(u*K(i,j) for i in range(cells))==p[j]
        # Original two sites have the same random atom.
        assert sum(u*(1-K(i,0)) for i in range(cells))==1-p[0]
print('143 exact marginal tests passed')
# Infinite-support proof uses a finite-depth grid with a last global block.
# Here exercise the same grouping on arbitrary rational masses and signed coordinates.
for N in (1,2,3,7,16,17,101,1001):
    sites=[(rng.randint(-10**4,10**4),rng.randint(-10**4,10**4)) for k in range(87)]
    weights=[rng.randrange(1,1000) for k in sites]
    m={k:F(N*w,sum(weights)) for k,w in enumerate(weights)}
    residual=m.copy()
    assigned={k:F(0) for k in m}
    total=0
    J=(N-1).bit_length()
    for j in range(J+1):
        q=defaultdict(list)
        for k,(x,y) in enumerate(sites):
            q[x//2**j,y//2**j].append(k)
        for block in q.values():
            v=sum(residual[i] for i in block)
            k=v//1
            total+=k
            if not k:continue
            for i in block:
                h=residual[i]*k/v
                residual[i]-=h
                assigned[i]+=h
            assert sum(residual[i] for i in block)==v-k<1
        assert total+sum(residual.values())==N
    assert sum(residual.values()).denominator==1
    assert all(assigned[k]+residual[k]==m[k] for k in m)
print('8 dyadic mass ledgers passed, including the final integer remainder')
print('Convergence and the entropy extension still require mathematical review.')
