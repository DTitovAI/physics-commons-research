"""Separate deterministic diagnostics for the leading edge and clock normalization."""
from math import exp,expm1,pi,sqrt,log
assert __debug__
lam=sqrt(2)
v=3-2*lam
b=3/(2*lam)
assert v>0 and abs(lam*b-1.5)<1e-14
def K(t,y,z):
    return exp(-(y-z)**2/(4*t))*(-expm1(-y*z/t))/sqrt(4*pi*t)
def P(t,y):
    return y*exp(-y*y/(4*t))/(sqrt(4*pi)*t**1.5)
# Integrate in log time, with a sign-sensitive Dirichlet-reflection control.
def integral(fun):
    n=12000
    return sum(fun(exp(-60+(i+.5)*128/n))*exp(-60+(i+.5)*128/n)
               for i in range(n))*128/n
pairs=[(.25,.25),(.25,8.),(8.,.25),(1.,2.),(5.,6.),(1.,1.)]
for y,z in pairs:
    assert abs(integral(lambda t: K(t,y,z))-min(y,z))<1e-9
    assert abs(integral(lambda t: P(t,y))-1)<1e-9
    assert abs(K(1e9,y,z)*1e9**1.5-y*z/sqrt(4*pi))<1e-6
print("half-line Green, boundary and moment checks",len(pairs))
def solve(L):
    a,h=1,L/v
    for _ in range(90):
        x=(a+h)/2
        if v*x+b*log(x)<L:a=x
        else:h=x
    return (a+h)/2
for offset in (-4,0,6):
    errors=[]
    for L in [1000.,10000.,100000.,1000000.]:
        T=solve(L)
        check=v*(T+offset)-L+b*log(L)
        errors.append(abs(check-(v*offset+b*log(v))))
        assert abs(v*T+b*log(T)-L)<1e-8
    assert all(h<g for g,h in zip(errors,errors[1:])) and errors[-1]<2e-5
print("clock normalization checks",12)
# The cap multiplier must be strictly below the asymptotic tail ratio.
for delta in (0.02,0.5,1.,4.):
    ratio=exp(v*delta)
    assert 1 < sqrt(ratio) < ratio
    assert 1.01*ratio > ratio
print("right boundary order checks",4)
print("These checks do not estimate the loss time or the offset.")
