"""Numerical stress tests of constants and sharp cases. Python 3 standard library."""
import math as m
from itertools import product

def J(n,x):
    term=(x/2)**n/m.factorial(n)
    vals=[term]
    for i in range(1,44):
        term*=-x*x/(4*i*(i+n))
        vals.append(term)
    return m.fsum(vals)

def root(n,lo,hi):
    assert J(n,lo)>0>J(n,hi)
    for _ in range(54):
        a=(lo+hi)*.5
        if J(n,a)>0: lo=a
        else: hi=a
    return (lo+hi)*.5

k=root(1,3.8,3.9)
q=root(0,2.4,2.5)
c=-J(0,k)
assert .39<c<.41
print("k, q, -J0(k), k^2:",*(round(x,10) for x in (k,q,c,k*k)))

def p(r):return J(1,k*r)/(k*c)
def d(r):return J(0,k*r)/c-p(r)/r
def d2(r):return -d(r)/r + (1/r**2-k*k)*p(r)
def g(r):return 1-d(r)**2-(p(r)/r)**2 if r<1 else 1-1/r**2

assert abs(d(1)+1)<1e-12 and abs(d2(1)-1)<1e-11
for h in (-1e-6,1e-6):assert abs(g(1+h)/h-2)<3e-5

# w = partial_x U = cos(theta) p' e_theta + sin(theta) (p/r) e_r
# Angular integration divided by pi. Its squared boundary trace integrates to 1.
N=8192
def sample(r):
    v=p(r)/r
    t=(d(r)-v)/r
    return (r*(d(r)**2+v*v), r*(d2(r)**2+3*t*t), r*k**4*p(r)**2)
values=[sample((i+.5)/N) for i in range(N)]
norm,grad,curl=[m.fsum(z)/N for z in zip(*values)]
print("translation: gradient - k^2 mass, corrected, curl - k^2 mass:",
      *(round(x,8) for x in (grad-k*k*norm,grad+1-k*k*norm,curl-k*k*norm)))
assert abs(grad+1-k*k*norm)<2e-6 and abs(curl-k*k*norm)<2e-6
assert grad<k*k*norm-.99

# A plateau covers a central hole. The active area is pi.
# y=J0(q sqrt(s)), s=r^2-h, h in units of pi. F is constant for s<0.
rows=[]
for i in range(N):
    s=(i+.5)/N
    y=J(0,q*m.sqrt(s))
    yp=-q*J(1,q*m.sqrt(s))/(2*m.sqrt(s))
    rows.append((s,y*y,yp*yp))
den=m.fsum(y for _,y,_ in rows)
for h in (0,.025,.5,2):
    Q=4*m.fsum((s+h)*z for s,_,z in rows)/den
    print("hole, active Rayleigh quotient:", h, round(Q,8))
    if h: assert Q>q*q
    else: assert abs(Q-q*q)<1e-6

# Exact combinatorial stress test of the two-sided signed strip.
n=0
for bits in product((0,1),repeat=14):
    left=sum(bits[:7])
    right=sum(bits[7:])
    price=sum((2*(i%7)+1)*x for i,x in enumerate(bits))
    assert price>=left**2+right**2>=(right-left)**2
    n+=1
print("two-sided strip masks:",n)
print("Diagnostics passed. These calculations are not a proof or an estimate of a0.")
