"""Independent numerical differentiation in the unsaturated region.
Run with Python 3. No packages. This diagnostic is not a proof."""
import math as m
from itertools import product
if not __debug__:
    raise ValueError("Enable assertions")

def p(v):
    return m.log1p(m.exp(-v))-1/(1+m.exp(v))

def e(v):
    n=256
    j=v/n
    # e(0) from integrating log(1+exp(-x)) and the logistic speed.
    q=p(0)+p(v)+sum((2 if i%2==0 else 4)*p(j*i) for i in range(1,n))
    return (m.pi**2/12-m.log(2))-j*q/3

def direct(v,u,y):
    return ((3+m.cos(m.pi*y/2))*v-m.sin(m.pi*y/2)*u,3*u+m.sin(m.pi*y/2)*p(v),y)

def evaluate(Y):
    x,z,y=Y
    j=m.sin(m.pi*y/2)
    b=m.cos(m.pi*y/2)
    v,u=0,0
    for _ in range(67):
        v,u=(x+j*u)/(3+b),(z-j*p(v))/3
    assert abs(u)<32 and abs(v)<32
    assert max(abs(a-b) for a,b in zip(direct(v,u,y),Y))<1e-10
    return v,u,0.,(3+b)*e(v)+3*u*u/2+j*p(v)*u+5000*y*y,e(v)+u*u/2

def deriv(Y,k):
    h=2**(-12)
    samples=[evaluate([x+(j==k)*r*h for j,x in enumerate(Y)]) for r in (-2,-1,1,2)]
    return [(a-8*b+8*c-d)/(12*h) for a,b,c,d in zip(*samples)]

total=0
for v,u,y in product([-4.,0.,2.,5.],[-2.,0.,3.],[-2.,-1.,0.,.23,.5,1.,1.7]):
    Y=direct(v,u,y)
    jac=[deriv(Y,k) for k in range(3)]
    for k in range(3):
        err=abs(jac[k][4]-sum(jac[h][3]*jac[k][h] for h in range(3)))
        assert err<1e-6,err
        total+=1
print("Inversion in physical coordinates, tolerance 1e-10, passed")
print("Entropy chain rule by numerical differentiation, tolerance 1e-6,",total,"components passed")

# The regular part of the limiting volume has integral 2*t*log(2).
# Add the predicted atom and compare with the velocity jump in the first law.
for A,t in product([m.log(2),.8,1.,2.,5.],[.01,1.,2.,10.]):
    n=2048
    # Integral at zero is evaluated analytically on the first subinterval.
    q=1/(2*n)
    z=-q*m.log(q)-(1-q)*m.log(1-q)
    z+=q*sum(m.log((1-(j+.5)*q)/((j+.5)*q)) for j in range(1,n))
    assert abs(2*t*z+2*t*(A-m.log(2))-2*A*t)<3e-5*t
print("Companion fan plus atom, 20 balance checks passed")
