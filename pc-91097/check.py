"""Independent numerical diagnostics for the corner, window and price estimates."""
import math
from fractions import Fraction as F

def integ(fn,a,b,n=512):
    h = (b-a)/n
    return h/3*math.fsum(fn(a+j*h)*(1 if j in (0,n) else 2+2*(j%2)) for j in range(n+1))

def W(x):
    return x**4/(4*math.sinh(x/2)**2) if x else 0.

def f(x):
    return x/(2*math.tanh(x/2)) if x else 1.

def price(x,t,beta):
    # Evaluate the defining thermal law with an independent inverse.
    H = 1/math.expm1(x)
    C = 1/math.expm1((1+beta)*x)
    return (math.log1p(1/(H*(1-t)+C*t))/x-1)/beta

def corner():
    # Two affine lines meeting inside a fixed interval. Compare the moving
    # intersection with two lines continued to their old endpoint.
    z,v,L,lam = 1.4,.4,.17,.7
    for k in (.1,.4,1.,1.7,3.2):
        for eps in (-1.e-5,1.e-5):
            def d(x):return v+(z-x)*L+eps
            def a(x):return v+(x-z)*L-k*eps
            def J(u):return u*u/2-lam*u
            cut=z+(1+k)*eps/(2*L)
            delta=integ(lambda x:W(x)*(J(d(x))-J(a(x))),z,cut,16)
            actual=2*delta/(eps*eps)
            G=W(z)*(lam-v)
            separate=-G*(1+k*k)/L
            rel=(actual-separate-G*(1-k)**2/(2*L))/max(1,abs(separate))
            assert abs(rel)<.0003
    print('Moving valley vs separate caps: 10 signed displacements passed')

corner()
count=0
for x in [.005,.2,.7,1.,3.,6.,9.,16.]:
    for t in [.05,.25,.5,.75,.95]:
        errors=[]
        for beta in [.005,.001,.0002]:
            p=price(x,t,beta)
            errors.append(abs((t-p)/(beta*t*(1-t))-f(x)))
            assert 0 < p < t and p > price(x+.02,t,beta)
            count+=1
        assert errors[-1] < .02 and errors[-1] < .2*errors[0]
print('Marginal expansion and ordering:',count,'samples passed')

count=used=0
for z in [.01,.1,.35,.65,.95,1.,1.4,2.,3.,4.,5.,6.,10.]:
    M=integ(W,0,z)
    a=integ(lambda x:(z-x)*W(x),0,z)/M
    alpha=W(z)*a/M
    fd=integ(lambda x:f(x)*W(x),0,z)/M
    assert alpha <= .75+1.e-8
    for length in [.01,.2,.4,.8,1.,2.,3.,4.,6.,12.,20.,40.]:
        e=z+length
        N=integ(W,z,e,2048)
        b=integ(lambda x:(x-z)*W(x),z,e,2048)/N
        fa=integ(lambda x:f(x)*W(x),z,e,2048)/N
        assert W(z)*b/N < 1.0000001
        count+=1
        if b<a: continue
        used+=1
        T=(b-a)/(fa-fd)
        k=M/N
        value=a+T*(f(z)-fd)
        assert value<=2*a*b/(a+b)+1.e-8
        assert 1-W(z)/M*value*(1-.5*(1-k)**2)>0
print('Window bounds:',count,'pairs,',used,'with nonnegative scaled tilt')
assert 1-F(3,4)*(1+F(1,2)-F(1,2)**2)==F(1,16)
print('Exact worst numerator bound 1/16. Numerical tests do not determine r0.')
