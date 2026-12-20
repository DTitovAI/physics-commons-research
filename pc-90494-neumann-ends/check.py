"""Exact scalar certificate for the three-dimensional Neumann theorem. No imports beyond Python's standard library."""
from fractions import Fraction as F
from math import comb
from itertools import product
from collections import defaultdict

class P(dict):
    # Three power-basis coordinates, ordered as x,y,u.
    def __init__(self,a):
        super().__init__(a if isinstance(a,dict) else {(0,0,0): F(a)})
    def __add__(self,b):
        z=P(self)
        for k,v in P(b).items(): z[k]=z.get(k,0)+v
        return P({k:v for k,v in z.items() if v})
    __radd__=__add__
    def __neg__(self): return P({k:-v for k,v in self.items()})
    def __sub__(self,b): return self+-P(b)
    def __rsub__(self,b): return -self+b
    def __mul__(self,b):
        z=defaultdict(F)
        for i,a in self.items():
            for j,w in P(b).items(): z[tuple(m+n for m,n in zip(i,j))]+=a*w
        return P({k:v for k,v in z.items() if v})
    __rmul__=__mul__
    def __pow__(self,n):
        a=P(1)
        for _ in range(n): a=a*self
        return a
    def __truediv__(self,b):return self*F(1,b)

def bernstein(p,extra=0):
    d=[max(i[j] for i in p)+(extra if j<2 else 0) for j in range(3)]
    for ax,m in enumerate(d):
        z=defaultdict(F)
        for i,v in p.items():
            j=i[ax]
            for k in range(j,m+1):
                z[i[:ax]+(k,)+i[ax+1:]]+=v*F(comb(k,j),comb(m,j))
        p=z
    return d,[(i,p[i]) for i in product(*(range(m+1) for m in d))]

def certificate(name,p):
    if name=='gap':
        # Subtract a positive quadratic; allow zero coefficients at the origin.
        p=p-(s*s+t*t)/1000
    for e in (0,2,4,8,16):
        d,b=bernstein(p,e)
        if all(c>=0 if name=='gap' else c>0 for i,c in b):
            print(name,d,len(b),'coefficients, zero:',sum(c==0 for i,c in b))
            return
    raise ArithmeticError((name,min(b,key=lambda z:z[1])))

def atan(k,m):
    return sum(F((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(m))
lo=16*atan(5,10)-4*atan(239,3)
hi=16*atan(5,11)-4*atan(239,4)
assert 3<lo<hi<4 and F(10132,100000)<1/hi**2<1/lo**2<F(10133,100000)
x,y,u=(P({tuple(int(j==i) for i in range(3)):F(1)}) for j in range(3))
q=(10132+u)/100000
for sign in (1,-1):
    print('sign',sign)
    s,t=2*x,sign*2*x*y
    D=1+s*t/12
    c=F(1,12)-q/2
    B=D-s*t*q/2
    N=D*(D+s*t*q/2)-8*q*q*(s+t)**2
    R=(F(1,12)+s*t/80)*D-(s+t)**2/144
    def Pnum(s,t):return (1+(s*s+s*t)/4+s**3*t/80)*B-c*s*s*N
    L,J=Pnum(s,t),Pnum(t,s)
    certificate('N',N)
    certificate('linear',4*R*B-3*q*N*D)
    certificate('correlation',6400*q*q*(1+s*t*(F(1,4)-2*q))**2-49*D*B)
    certificate('slope',L-10*c*s*s*N)
    certificate('slope2',J-10*c*t*t*N)
    certificate('gap',N*L*J-D**5*B**3)
print('All exact polynomial checks passed.')

# Section 4. Both transverse terms contribute when comparing the traces.
b=F(1,10)
factor=1/(1-2*b)
Tmax=2*F(3,4)+F(3,4)**(-2)-3
assert factor==F(5,4) and Tmax==F(5,18)
norm_bound=(1/F(7,10)**2+2*b**2)*factor**2
assert norm_bound==F(5049,1568)<F(13,4)
margin=1-F(2,3)*F(13,4)*Tmax
assert margin==F(43,108)>0
print('Trace factor:',factor,'squared-norm factor:',norm_bound,'log determinant margin:',margin)
