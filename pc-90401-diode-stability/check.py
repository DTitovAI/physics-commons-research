"""Finite bounds for PC-90401. Python 3, python-flint 0.8.0."""
from flint import arb, ctx
ctx.prec = 140
Q = arb
pi = Q.pi()
def test(flag):
    if not flag:
        raise ArithmeticError("bound not certified")
p = Q(7)/2
B = Q('2.81')
test(pi**2/p>B and pi**2/4 < Q('.88')*B)
for a in [p,Q(6)]:
    D=a*a/24
    A=a-D-Q(3)/2
    test(A>Q('1.48') and D<A**2/4 and A-(1+A).log()-D>Q('.06'))
test((1-p/12)**2/(Q('2.48')**2)<1/Q(12))
test((-Q(3)).exp()>Q('.03')*Q('1.25')**2)
for m,coeff,goal in [(2,4*(6+3*p*4),Q('.04')),(3,4*9*(36+2*p*27),Q(1))]:
    e=lambda i:(i-1)*(Q(i)+Q('.5'))
    test((1+1/Q(m))**5*(-p*(e(m+1)-e(m))).exp()<Q('.001'))
    test(Q('1.01')*coeff*(-p*e(m)).exp()<goal)
print("narrow tilt, margins and tails certified")
def sinc(t):
    return t.sin()/t
z=B*(Q(7)/8)**2
test((8*z**3-12*z**2)*2/pi>14)
test(Q('2.1')**4+12*Q('2.1')**2/(4*B)+12/(4*B)**2<25)
w=".19 .67 .93 1.01 .97 .87 .73 .58 .44 .32 .22 .15 .099 .061 .036 .019".split()
value=Q(0)
for j,low in enumerate(w):
    l=1+Q(j)/20
    r=l+Q(1)/20
    u=B*l**2
    bound=(16-48/u+12/u**2)*l**4*(B*(1-r*r)).exp()*sinc(pi*r/2)
    test(bound>Q(low))
    value+=Q(low)*((r-1)**3-(l-1)**3)/3
test(value>Q('.034'))
mass=Q(0)
moment=Q(0)
for k,mult in [(1,1),(2,1),(3,2)]:
    a=Q(max(k,2))
    d=a-k
    L=2*B*a-4/a
    h=mult*25*k*a**4*(-B*(a*a-1)).exp()/L
    mass+=h
    moment+=h*(d*d+2*d/L+2/L**2)
test(mass<Q('.0285') and moment<Q('.0123'))
print("broad normalized positive second moment lower bound",value)
print("absolute tail mass and second moment upper bounds",mass,moment)
test(1-Q('3.2').cos()>Q('.19')*Q('3.2')**2)
test(Q('.19')*Q('.034')>Q('.0123')/2)
test(Q('.58')*(Q('.30')-(Q('1.6').sin()-Q('.4').sin())/4)>Q('.057'))
test(Q('.58')*Q('.15')>Q('.057'))
def decay(a):
    return (-B*(a*a-1)).exp()
test(70*(B*2)**3*decay(Q(2))+210*(B*Q('2.75'))**3*decay(Q('2.75'))<3)
for v in [Q(1)/4,Q(1)]:
    test((1-v/2)*(B*v*(2-v)).exp()>2)
for v in [Q(1)/4,Q(3)/4]:
    test((1-v)*(B*v*(2-v)).exp()>2)
v=Q(1)/4
test((B*v*(2-v)).exp()-(-B*v*(2+v)).exp()-4*B*v>Q('.3'))
test((15*B/16).exp()-1-4*B>Q('.3'))
test((4*(1+8*B+pi)+6)*decay(Q(2))<Q('.03'))
test(Q(2)**5*(-5*B).exp()<Q('.5'))
print("broad sign comparisons certified")
print("Finite estimates only. The interpolation identities and the physical limit require the proofs.")

# Separate floating-point checks. No inference about all cells from these.
import math as m
def sinc0(x):
    return m.sin(x)/x if x else 1.
def compare(p,b,t):
    # Use physical-space samples and the independent Fourier expression.
    a=2*m.pi*b
    rt=m.sqrt(p)
    def g(t):
        return m.sqrt(m.pi/p)*m.exp(-m.pi*m.pi*t*t/p)*sinc0(a*t)
    def dg(t):
        return (-2*m.pi*m.pi*t/p-1/t)*g(t)+m.sqrt(m.pi/p)*m.exp(-m.pi*m.pi*t*t/p)*m.cos(a*t)/t
    def K(n):
        return m.sqrt(m.pi)/(4*b*rt)*(m.erf((n+b)*rt)-m.erf((n-b)*rt))
    def dK(n):
        return (m.exp(-p*(n+b)**2)-m.exp(-p*(n-b)**2))/(2*b)
    first=2*t*sum(-n*dK(n)*(1-sinc0(2*m.pi*n*t))-K(n)*(1-m.cos(2*m.pi*n*t)) for n in range(1,90))
    second=sum(k*(g(k-t)-g(k+t)+2*t*dg(k)) for k in range(1,90))
    test(abs(first-second)<1.e-10 and first>=-1.e-11)
    return abs(first-second)
errors=[compare(p,b,t) for p in (.125,1.,3.49,3.5,3.51,6.,12.)
        for b in (.06,.19,.25) for t in (.01,.36,.77,1.)]
print("Independent evaluations of (4) and (6):",len(errors),"comparisons, all within 1e-10")
def physical(c,s,M,points,a):
    def G(u):
        v=m.hypot(u,2*s)
        return u/v*m.tanh(v/(2*c))
    def kernel(u):
        return (G(u+a)-G(u-a))/2
    x=[(M*t,w) for t,w in points]  # site phases in turns
    lhs=0.
    for j in range(120):
        lam=m.hypot(2*s,m.pi*c*(2*j+1))
        q=m.exp(-lam/M)
        for v,w in x:
            for y,z in x:
                t=(a+2*m.pi*(v-y))/M
                lhs+=4*c*w*z*q*m.sin(t)/(1-2*q*m.cos(t)+q*q)
    rhs=M*sum(w*z*kernel(2*m.pi*(v-y+k*M)) for v,w in x for y,z in x
              for k in range(-2500,2501))-a/m.pi
    test(abs(lhs-rhs)<1.e-7)
for c,s in [(.17,.09),(.5,.42),(1.,2.)]:
    physical(c,s,4,[(.03,.12),(.21,.8),(.84,.08)],.89)
    physical(c,s,3,[(0.,1/3),(1/3,1/3),(2/3,1/3)],1.4)
print("Translated current and periodized line kernel: 6 comparisons within 1e-7")

# Exact sparse supports, including a nearly empty arc and wraparound.
from fractions import Fraction as Qrat
from itertools import combinations
def subsets(n):
    for k in range(1,n+1):
        yield from combinations(range(n),k)
def G(points,n,total):
    gaps=[Qrat(b-a,total) for a,b in zip(points,points[1:]+(points[0]+total,))]
    raw=Qrat(n-len(points),n)+sum(abs(l-Qrat(1,n)) for l in gaps)
    test(raw==2*sum(max(Qrat(0),l-Qrat(1,n)) for l in gaps))
    return raw
cases=0
for pts in subsets(7):
    for new in subsets(7):
        N=max(3,len(pts))
        extra=len(set(new)-set(pts))
        M=N+extra
        test(G(pts,N,7)<=G(new,M,7)+Qrat(2*extra,N))
        cases+=1
test(Qrat(7,10)**2-1/(4*Qrat(4,5)**2)==Qrat(159,1600))
test(Qrat(19,24)+Qrat(1,4)==Qrat(5,6)+Qrat(5,24)==Qrat(25,24))
print("Exact support-edit comparisons",cases)
