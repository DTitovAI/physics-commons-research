"""Finite checks of signs, length exponents and exterior tests. Standard library."""
from math import erf, exp, sqrt, gamma, pi, log, isclose
from fractions import Fraction as F
from itertools import combinations_with_replacement

def close(a,b,eps=2e-9):
    assert isclose(a,b,abs_tol=eps,rel_tol=eps),(a,b)

# Round fractional selectors even if a particle sits inside the gap.
cases=0
for n in [1,3,5,7]:
    for raw in combinations_with_replacement(range(9),n):
        y=[F(i,8) for i in raw]
        a=abs(sum(y)-F(n,2))
        b=sum(t*(1-t) for t in y)
        assert a+2*b>=F(1,2)
        cases+=1
half=[F(1),F(1,2),F(0)]
assert sum(half)==F(3,2) and 2*sum(t*(1-t) for t in half)==F(1,2)
print("Odd-count selectors including a central particle:",cases,"exact tests passed.")

# Independently integrate the neutral negative-power Gaussian representation
# on a logarithmic scale. Use the off-diagonal formula to avoid cancellation.
from math import expm1
for a in [.4,1.,1.7]:
    c=a/gamma(1-a/2)
    for pts in [[-1.,.3,1.7],[0.,0.,1.],[0.,.3,33.]]:
        w=[1.,1.,-2.]
        pairs=[(w[i]*w[j],abs(pts[i]-pts[j])) for i in range(3) for j in range(i)]
        exact=-sum(u*r**a for u,r in pairs)
        step=.025
        val=0.
        for j in range(-4200,4201):
            t=exp(step*j)
            val+=c*t**a*sum(u*expm1(-(r/t)**2) for u,r in pairs)*step
        close(val,exact)
        assert exact>0
print("Negative powers, diagonal convention and coincident test passed.")

# 1D eroded interval and heat smoothing. Integrate against the background
# using an antiderivative, including points exactly on the boundary.
for L in [16.,125.,4096.]:
    for R in [1.,L**.25,L/3,L*.5]:
        def psi(x):
            return .5*(erf((x-R)/(2*R))-erf((x-L+R)/(2*R)))
        def ant(x):
            return x*erf(x/(2*R))+2*R/sqrt(pi)*exp(-(x/(2*R))**2)
        def bulk(x):
            return .5*(ant(x-R)-ant(x-L+R))
        background=bulk(L)-bulk(0.)
        assert 0<=L-background<=4*R
        for x in [-20*L,-1,0,L,L+1,5*L]:
            assert psi(x)<=1-erf(.5)+1e-12
        n=int(L)
        for count in [0,1,n//2,n]:
            qpsi=count*psi(0.)+(n-count)*psi(L/2)-background
            assert erf(.5)*count<=L-background+abs(qpsi)+1e-10
print("Exterior and boundary points at several scales passed.")

for d,s in [(1,-.01),(1,-1.95),(2,-.6),(3,0.),(3,.99),(8,2.)]:
    alpha=d-s
    for L in [1e2,1e6,1e12]:
        p=L**(d-1)
        R=L**(1/(1+alpha))
        close(p*R,sqrt(p*R**(1-alpha)*L**d))
        a=sum((2.**j)**alpha*exp(-4.**j)*(1+2.**(-j)) for j in range(-110,6))
        b=sum((2.**j/R)**alpha*exp(-4.**j)*(R+R/2.**j) for j in range(-110,6))
        close(a,b*R**(alpha-1))
    for U,k in [(1.,.002),(11.,.01),(4.,.8)]:
        M=max(U,1/k)
        piece=(2**alpha-1)/alpha*M**alpha*exp(-(M*k)**2)
        assert piece>=.99*exp(-1)*(2**alpha-1)/alpha*k**(-alpha)*exp(-(U*k)**2)
print("Shell scaling, balanced exterior powers and multiplier lower tests passed.")

# One-dimensional control. At d+s=0 the general tree estimate does
# not decay. Monotone quantile intervals use a different sum.
assert sum(2**(-j)*2**j for j in range(32))==32
for exponent in [1.,1.4,1.99]:
    t=2**(exponent-2)
    close(sum(t**j for j in range(64)),(1-t**64)/(1-t))
    assert 0<t<1
for count in [0,1,2,3]:
    for frac in [F(0),F(1,3),F(9,10)]:
        m=count+frac
        right=17-7-m
        assert (m-frac).denominator==(right+frac).denominator==1
print("Integer collar adjustment and nonsummable tree control passed.")
print("Finite consistency checks only. No test of the infinite-volume theorem.")
