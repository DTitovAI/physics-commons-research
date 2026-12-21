"""Checks for the thin-film envelope and finite-thickness bounds."""
from math import sin,cos,atan,pi,sqrt,exp,expm1
import cmath as cm

def h(t):
    return t*(1-12*t*(atan(1/(3*t))-atan(1/(4*t)))) if t else 0.
def hp(t):
    return 2*h(t)/t-1+12*t*t*(3/(9*t*t+1)-4/(16*t*t+1))
def tangent(t):return (1-t)*hp(t)+h(t)-h(1)
lo,hi=.39,.4
assert tangent(lo)>0>tangent(hi)
for j in range(55):
    t=(lo+hi)/2
    if tangent(t)>0:lo=t
    else:hi=t
f=.8
mix=lambda x: ((1-x)*h(t)+(x-t)*h(1))/(1-t)
coef=7.2*mix(f)
assert .39200<t<.39202 and .71064<coef<.71066
for j in range(10001):
    x=j/10000
    assert h(x)<=mix(x)+1e-12
for x in [t,.8,1]:
    direct=sum(x/(1+(4*x/(1+(j+.5)/30000))**2) for j in range(10000))/10000
    assert abs(h(x)-direct)<1e-10
print("tangent %.9f, two-patch coefficient %.9f, uniform columns %.9f, gain %.6f%%"%(t,coef,7.2*h(f),100*(coef/(7.2*h(f))-1)))

def reflect(k,q,tm,layers):
    # List of (relative permittivity, thickness) from the mirror outward.
    Y=None
    for e,d in layers:
        v=cm.sqrt(e-1+q*q)
        Yc=e/v if tm else v
        w=k*v*d
        if Y is None:Y=1j*Yc/cm.tan(w)
        else:Y=(Y*cm.cos(w)-1j*Yc*cm.sin(w))/(cm.cos(w)-1j*Y/Yc*cm.sin(w))
    Y0=1/q if tm else q
    return (Y0-Y)/(Y0+Y)
def absorption(k,q,tm,layers):return 1-abs(reflect(k,q,tm,layers))**2
k=1.25
q=.8
e=1+4j/k
for flag in (False,True):
    assert abs(reflect(k,q,flag,[(1,.15)])+cm.exp(2j*k*q*.15))<1e-13
target_tm=4*(1-q*q)*k*e.imag*f/(q*abs(e)**2)
target_te=4*q*k**3*e.imag*(1-(1-f)**3)/3
for d in [.01,.003,.001,.0003]:
    stack=[(1,d*(1-f)),(e,d*f)]
    r=absorption(k,q,True,stack)/(target_tm*d)
    s=absorption(k,q,False,stack)/(target_te*d**3)
    print("planar ratios to leading TM, TE at d=%.4g: %.8f %.8f"%(d,r,s))
assert abs(r-1)<.001 and abs(s-1)<.0001

# Test the symbol estimate for shifted orders by Frobenius norm.
def kernel(k,a,r):
    u=sqrt(sum(x*x for x in a))
    if not k and not u:return [0j]*9
    w=cm.sqrt(k*k-u*u)
    assert abs(w)>1e-12
    v=(*a,w if r>=0 else -w)
    return [(k*k*(i==j)-v[i]*v[j])*.5j*cm.exp(1j*w*abs(r))/w
            for i in range(3) for j in range(3)]
tests=0
for x in [0,.4,1.0001,2,4,8,30,200,1000]:
    for theta in [0,.6,1.73,2.7,pi]:
        G=(x*cos(theta),x*sin(theta))
        for k in [.91,1.14]:
            s=(.52,-.31)
            a=tuple(G[i]+k*s[i] for i in range(2))
            v=sum(y*y for y in a)
            B=32*k if x>=4*k else max(32*k,4*(k*k+v)/sqrt(abs(k*k-v))+2*x)
            for r in [-.2,-.01,1e-7,.05,.9]:
                H=sqrt(sum(abs(y-z)**2 for y,z in zip(kernel(k,a,r),kernel(0,G,r))))
                assert H<=B
                tests+=1
print(tests,"modal kernel tests passed")
for d in [.01,.003,.001]:
    err=0.
    for j in range(1,30001):
        u=2*pi*j
        err+=2*(sin(pi*j*.33)/(pi*j))**2*(1+expm1(-2*u*d)/(2*u*d))
    assert err<d*(3+2*abs(cm.log(d)))
    print("edge defect partial sum at d=%.4g: %.8f"%(d,err))

# Laplace inequality, TE and TM. No choice of depth is relaxed here.
tests=0
for p in [.02,.2,1,5]:
    for q in [.6,.8,1.]:
        for tm in (True,False):
            for d in [.02,.24]:
                for first in (True,False):
                    chi=8+4/p
                    layers=[(1+chi,d/2),(1,d/2)]
                    if not first:layers.reverse()
                    r=reflect(1j*p,q,tm,layers)
                    req=exp(-2*p*q*d)
                    t2=q if tm else 1/q
                    n2=(1-q*q)/q if tm else 0.
                    x0=0 if first else d/2
                    # Exact integral of the squared mirror field over the occupied half.
                    x1=x0+d/2
                    a=p*q
                    J=(exp(-2*a*(d-x1))-exp(-2*a*(d-x0))+
                       exp(-2*a*(d+x0))-exp(-2*a*(d+x1)))/(2*a)
                    lo=req+p/2*(q*q*chi/(q*q+chi)*t2*(J-d*req)-chi*n2*(J+d*req))
                    assert abs(r.imag)<1e-12 and -r.real>=lo-1e-12
                    tests+=1
print(tests,"Laplace mirror bounds passed")
d=.02
cap=4*8*34*d**3*7/24
assert cap<.00254 and 1-exp(-.48)-cap>.378
print("finite TE cap %.9f, proxy floor %.9f, gap floor %.9f"%(cap,1-exp(-.48),1-exp(-.48)-cap))
for q in [.6,.8,1.]:
    total=0.
    for j in range(2000):
        k=1+(j+.5)/2000
        A=absorption(k,q,False,[(1,d/2),(9+4j/k,d/2)])
        assert 0<=A<=cap
        total+=2*A/k**2/2000
    print("finite planar TE, q=%.1f, weighted midpoint total %.10g"%(q,total))
fac=(1-.04**2/6)**2/(1+sqrt(80)*4*.5*d*d)**2
assert fac>.985
for j in range(21):
    k=1+j/20
    for q in [.6,.8,1.]:
        a0=absorption(k,q,False,[(1,d/2),(9+4j/k,d/2)])
        assert a0>=fac*4*q*k**3*(4/k)*d**3*7/24
print("finite planar lower prefactor %.9f"%fac)

print("PASS")
