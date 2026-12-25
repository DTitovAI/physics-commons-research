"""Finite algebraic and numerical checks for the disk variation, Python 3.9+."""
from math import pi,sqrt,log,cosh,atanh
from cmath import exp
from random import Random
rng=Random(9133)
def assert_close(x,y,tol=2e-10):
    assert abs(x-y)<=tol*(1+abs(y)),(x,y)
def delta(z):return 1-abs(z)**2
def rnd():return sqrt(rng.random())*exp(2j*pi*rng.random())
def phase(z):return z/abs(z) if z else 0
def residual(z,v):return delta(z)*v-phase(v)
def poly(z):return (1+2j)+z-1.2j*z*z
def gamma(z,a,tau):return tau*(z-a)/(1-a.conjugate()*z)
def deriv(z,a,tau):return tau*delta(a)/(1-a.conjugate()*z)**2
bad_phase=0
for j in range(1200):
    a,z=0.995*rnd(),0.975*rnd()
    tau,chi=phase(rnd()),phase(rnd())
    b=-tau*a
    x=gamma(z,a,tau)
    d=deriv(z,a,tau)
    v=0j if j%13==0 else 5*rnd()
    f_x=chi*v/d
    h_x=chi*(1-a.conjugate()*z)*poly(z)/d
    assert_close(delta(x),delta(z)*abs(d))
    assert_close((1-b.conjugate()*x)*(1-a.conjugate()*z),delta(a))
    assert_close(abs(h_x),delta(b)**2*abs(poly(z))/abs(1-b.conjugate()*x)**3)
    lhs=residual(x,f_x)*h_x.conjugate()*abs(d)**2
    rhs=delta(a)*residual(z,v)*poly(z).conjugate()/(1-a.conjugate()*z)
    assert_close(lhs,rhs)
    if abs(lhs*chi-rhs)>1e-6:bad_phase+=1
    eps=0.23
    change=((delta(x)*abs(f_x-eps*h_x)-1)**2-(delta(x)*abs(f_x)-1)**2)/delta(x)
    bound=-2*eps*(residual(x,f_x)*h_x.conjugate()).real+eps**2*delta(x)*abs(h_x)**2
    assert change<=bound+1e-9*(1+abs(bound))
assert bad_phase>1000
print('1200 pullback, cost and support tests passed, including zero inputs')
print('Omitting the phase is detected in',bad_phase,'tests')
# H=z^j conjugate(z)^k, p=z^l. Angular integration leaves mode k+l-j.
# Check a case where only testing at the origin would see zero.
a=0.54+0.41j
count=96
tested=0
for j,k,l in [(1,2,3),(0,0,0),(3,1,0),(4,1,3),(1,4,0)]:
    n=k+l-j
    for r in [0.23,0.63,0.96]:
        exact=0 if n<0 else a.conjugate()**n*r**(j+k+l+n)
        z=[r*exp(2j*pi*u/count) for u in range(count)]
        numerical=sum(x**j*x.conjugate()**(k+l)/(1-a.conjugate()*x) for x in z)/count
        assert_close(exact,numerical)
        tested+=1
print(tested,'mixed angular moment tests passed')
# Inverse and forward multiplicities. A cyclic rotation group enhances
# multiplicity but is not itself cocompact.
for m in (1,2,3,7,12,72):
    a=0.81+0.1j
    right=[gamma(0,a,exp(2j*pi*i/m)) for i in range(m)]
    left=[gamma(exp(2j*pi*i/m)*0,a,1) for i in range(m)]
    assert len(set(left))==1 and len(set(right))==m
    for b in right:assert_close(delta(a),delta(b))
# Disk cutoff and area comparison for shells, in the metric used in the proof.
for t in (0.1,0.4,0.9):
    K=1.02*(1+t)/(1-t)
    for r in (0.985,0.999,0.99999):
        a=sqrt(1-K*delta(r))
        for i in range(120):
            z=t*exp(2j*pi*i/120)
            assert abs(gamma(z,a,1))<r
        assert_close(2*log(cosh(atanh(r))),-log(delta(r)))
print('Multiplicity examples and 1080 inverse disk inclusions passed')
print('Internal checks only. Compactness and strict asymptotic gain require the proof.')
