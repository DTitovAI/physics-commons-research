"""Rational certificates for the two numerical inequalities. Standard library only."""
from fractions import Fraction as Q
from math import comb
from itertools import zip_longest
class P(tuple):
    def __new__(cls,*a):return tuple.__new__(cls,map(Q,a))
    def __add__(p,q):return P(*(a+b for a,b in zip_longest(p,poly(q),fillvalue=Q(0))))
    __radd__=__add__
    def __neg__(p):return P(*(-a for a in p))
    def __sub__(p,q):return p+-q
    def __rsub__(p,q):return q+-p
    def __mul__(p,q):
        q=poly(q)
        v=[Q(0)]*(len(p)+len(q)-1)
        for i,a in enumerate(p):
            for j,b in enumerate(q):v[i+j]+=a*b
        return P(*v)
    __rmul__=__mul__
    def __pow__(p,n):
        q=P(1)
        for i in range(n):q*=p
        return q
    def mean(p):return sum(a*Q(comb(i,i//2),2**i) for i,a in enumerate(p) if i%2==0)
def poly(x):return x if isinstance(x,P) else P(x)
u=P(0,1)
T=[P(1),u]
U=[P(1),2*u]
for j in range(2,9):
    T.append(2*u*T[-1]-T[-2])
    U.append(2*u*U[-1]-U[-2])
b=[Q(v,10**6) for v in [298370,-6524,-2947,1317,-370,74]]
H=1+sum(a*T[k] for k,a in enumerate(b,1))
assert sum(map(abs,b))<Q(32,100)
radius=1+sum((1-4*k*k)*a*T[k] for k,a in enumerate(b,1))
d=(H*radius).mean()
assert d==1-sum((4*k*k-1)*a*a/2 for k,a in enumerate(b,1))>0
# Bernstein coefficients on equal subintervals of [-1,1].
def cert(p,steps):
    n=len(p)-1
    for i in range(steps):
        t=-1+Q(2,steps)*(i+u)
        a=sum(c*t**j for j,c in enumerate(p))
        for k in range(n+1):
            yield sum(a[j]*Q(comb(k,j),comb(n,j)) for j in range(k+1))
rmin=min(cert(radius,8))
assert rmin>Q(1,5)
X=sum(Q(a,10**6)*T[k] for k,a in enumerate([-114576,136101,-89968,43212,-16172,4610,-835],2))
Y=sum(Q(a,10**6)*U[k-1] for k,a in enumerate([11459,9662,-14391,9688,-4612,1679,-424],2))
v2=1-u*u
assert X.mean()==(u*X).mean()==(v2*Y).mean()==0
norm=Q(1,4)*((3+u)*X**2+2*v2*X*Y+(3-u)*v2*Y**2)
extra=(-Q(2,3)*H**2*X-Q(8,45)*H**5*norm).mean()
W=sum((1-H)**j for j in range(18))
assert H*W==1-(1-H)**18
base=(Q(1,4)*(3-u)*W).mean()
upper=Q('10.393151')
assert extra>Q(78,100000) and base>0 and d*(base+extra)**2*upper**2>64
a=Q(41,25)
t=(a*a+1)/(3*(a*a-1))
c2=(1+t)**2*(a*(1-t)+t/a)
lower=Q('9.814891')
assert 0<t<1 and c2*lower**2<256
print('radius lower certificate',rmin,'area/pi',d)
print('dimensionless moment gain',extra)
print(lower,'< D_* <',upper)
