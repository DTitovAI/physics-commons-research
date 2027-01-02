"""Rational checks independent of the Fourier library and its exp routine.
Only standard Python integer and rational operations enter the tests.
"""
from fractions import Fraction as Q
from math import factorial
from collections import Counter

def need(p):
    if not p:
        raise ArithmeticError('bound failed')

# Bounds for e^(-x), x>=0. Bound the remaining series by the
# geometric progression beginning at the first discarded term.
def neg(x):
    x=Q(x)
    need(0<=x<=10)
    a=sum(x**j/factorial(j) for j in range(51))
    b=a+x**51/factorial(51)/(1-x/52)
    return (1/b,1/a)
def lo(x):return neg(x)[0]
def hi(x):return neg(x)[1]

# Supplied lattice with n=i^2+ij+j^2. Square truncation. Outside
# it ring m has 8m points and n>=3m^2/4.
N=40
z=Counter(i*i+i*j+j*j for i in range(-N,N+1)
          for j in range(-N,N+1) if (i,j)!=(0,0))
need([z[j] for j in range(1,7)]==[6,0,6,6,0,0])
def Z(p):
    unit=10**19
    lower=Q(sum((unit*k)//n**p for n,k in z.items()),unit)
    upper=lower+Q(len(z),unit)+8*Q(4,3)**p/((2*p-2)*N**(2*p-2))
    return lower,upper
a,b=Z(3)
g,h=Z(6)
def low(d):return 6*d**(-12)*(a*d**6-h)
def high(d):return 6*d**(-12)*(b*d**6-g)

# Bound F' without invoking any library interval functions.
R=Q(115,100)
m=Q(98,100)
need(Q(2645,1000)**2<7)
need(25*(m-R/Q(2645,1000))**2>Q(74,10))
v=hi(Q(74,10))
need(Q(16*25,18)*49*v**7/(1-v*Q(64,49))<Q(1,10**17))
need(Q(173,100)**2<3 and m*Q(173,100)-R>Q(54,100))
need(25*hi(25*Q(54,100)**2)+Q(100,3)*hi(8)**2+Q(1,10**17)<Q(1,40))
need(25*(2*m-R)**2>16)
need(hi(1)<Q(10,27) and 25**2*25**2<(3*18)**2*135)
def loss(d,x):return Q(25,3)*d*x*lo(25*x*x)
need(min(loss(m,x) for x in (Q(11,100),Q(17,100)))>Q(1,40))
print('PASS. Omitted pressure below 1e-17. -0.72 < p < 0.')

# Explicit signs of d e'(d) with the most adverse local slope.
need(high(m)+m*m/2+Q(3,20)*13/m**3<0)
need(low(Q(1))-Q(1,2)-Q(18,10)*Q(18,25)>0)
l,u=Q(995,1000),Q(996,1000)
P=min(loss(l,x) for x in (Q(115,1000),Q(155,1000)))-Q(1,40)
need(high(l)-Q(18,10)*P<0 and low(u)-Q(18,10)*Q(18,25)>0)
need(high(Q(9901,10000))<0 and low(Q(9902,10000))>0)
print('PASS. d in (0.98,1). At total Gaussian depth 0.1 alone, d in (0.995,0.996).')
print('Pure reference d in (0.9901,0.9902). Omitting shifted pressure gives a wrong scale.')

# One pair well, by the ordinary radial derivatives.
q=Q(21,20)
need(156-84*q**6-Q(12,10)*q**9-(5+Q(1,6)+4*q*q)*q**14>0)
need(min(12*(r**-7-r**-13) for r in [q,Q(5,4)])>1)
need(2*Q(5,4)/12+Q(1,2)<1)
print('PASS. Single well, including the joint local and inverse-cube terms.')

# Cumulative pressure loss for 10 percent total depth.
for u in [4,8]:
    need(lo(u)*sum(Q(u**j,factorial(j)) for j in (4,5,6))>Q(27,100))
need(sum(Q(8**j,factorial(j)) for j in range(4))<Q(8**4,24))
need(Q(3,10)*(24+6*Q(18,25))<Q(7,8)*36*Q(27,100))
need(Q(3,10)*12*Q(18,25)<Q(7,8)*36)
print('PASS. Shifted term leaves at least 1/8 of the reference excess.')

# Upper bounds at contact indices n>=25 and weighted spatial s>=23.
need(25*(m-R/Q(47,10))**2>13 and Q(47,10)**2<23)
need((24*hi(Q(23,10))**25/lo(4))/(1-hi(Q(23,10)))<Q(1,10**15))
need(2000*hi(Q(29,10))**72/lo(4)/(1-hi(Q(29,10)))<Q(1,10**30))
need(112*hi(Q(29,10))**23/lo(4)<Q(1,10**12))
print('PASS. Infinite interpolation tail budgets.')

# Six contacts. Bound all further sites by disjoint unit-diameter disks.
need(25*(m-R/Q(173,100))**2>Q(24,10))
t=hi(4)
need(1+3*t**2+4*t**3+Q(16,6)*7**2*t**6/(1-Q(64,49)*t)<Q(101,100))
need(Q(1,2)-Q(100,101)<-Q(49,100))
def geom(x):return x**3*(3-2*x)/(1-x)**2
need(9*(3*geom(t)/t+geom(hi(Q(24,10)))/3)<Q(1,20))
print('PASS. Total later-shell magnitude < 0.05, missing contact cost > 0.49.')

# Stress test for the same uncut formula in the square-favouring region.
# Every triangular spacing versus just two shells of a unit square.
from math import isqrt
R0=Q(7,5)
e=Q(11,10)
need(Q(14,10)**2<2<Q(1415,1000)**2)
square_upper=-2+2*(Q(1,64)-Q(2,8))-2*e*(1-25*Q(15,1000)**2)
need(square_upper < -Q(46,10))
# r^4 G(r) <= (1.5)^4. The log derivative is negative from 1.5 on.
need(4<Q(50*15,10)*Q(1,10))
cap=e/2*16*Q(3,2)**4
start=Q(65,100)
need(g/2-b*start**6-cap*start**8>0)
need(-b/2**6-cap/2**4>-Q(45,10))
need(25*(start-R0/5)**2>3)
q=hi(3)
tail=16*q**25*(25-24*q)/(1-q)**2
need(tail<Q(1,10**25))
need(sum(1 for n in z if n<25)==10)
shells=[]
for n,k in z.items():
    if n>=25:continue
    c=isqrt(n*10**20)
    shells.append((Q(c,10**10),Q(c+1,10**10),k))
def tri(l,r,depth=0):
    total=tail
    for x,y,k in shells:
        t=max(0,l*x-R0,R0-r*y)
        # e^(-v) <= (1+v/32)^(-32), rounded up before summing
        a=(1+25*Q(t)**2/32)**32
        total+=Q(-(-k*a.denominator*10**16//a.numerator),10**16)
    if (g/2)/r**12-b/l**6-e*total/2 > -Q(45,10):
        return 1
    need(depth<20)
    u=(l+r)/2
    return tri(l,u,depth+1)+tri(u,r,depth+1)
leaves=tri(start,Q(2))
print('PASS. At (R,depth)=(1.4,1.1), square < -4.6, every triangular lattice > -4.5.')
print('Cover on [0.65,2]:',leaves,'closed intervals. Both outer ranges checked separately.')
