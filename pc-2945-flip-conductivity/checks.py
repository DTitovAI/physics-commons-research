"""Rational directional derivatives and a full sign-cube transform. Python 3."""
from fractions import Fraction as F
from itertools import product

class Jet:
    def __init__(self,x,dx=0): self.x,self.dx=F(x),F(dx)
    def __add__(self,b):
        b=jet(b)
        return Jet(self.x+b.x,self.dx+b.dx)
    __radd__=__add__
    def __neg__(self): return Jet(-self.x,-self.dx)
    def __sub__(self,b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __mul__(self,b):
        b=jet(b)
        return Jet(self.x*b.x,self.dx*b.x+self.x*b.dx)
    __rmul__=__mul__
    def __truediv__(self,b):
        b=jet(b)
        return Jet(self.x/b.x,(self.dx*b.x-self.x*b.dx)/(b.x*b.x))
def jet(b): return b if isinstance(b,Jet) else Jet(b)

def gradient(q,m2,beta):
    n=len(q)
    r=[q[(i+1)%n]-q[i] for i in range(n)]
    f=[z+beta*z*z*z for z in r]
    return [m2*q[i]+f[i-1]-f[i] for i in range(n)]

def test(q,p,m2,beta,w):
    n=len(q)
    u=gradient(q,m2,beta)
    q=[Jet(a,b) for a,b in zip(q,p)]
    p=[Jet(a,-b) for a,b in zip(p,u)]
    u=gradient(q,m2,beta)
    h=Jet(0)
    for i in range(n):
        for d,c in ((1,F(3,7)),(2,F(-2,5))):
            j=(i+d)%n
            r=q[j]-q[i]
            k=1+3*beta*r*r if d==1 else Jet(1)
            dk=6*beta*r if d==1 else Jet(0)
            h+=w[i]*c*((p[j]*u[i]-p[i]*u[j])/k-p[i]*p[j]*(p[i]+p[j])*dk/(k*k))
    return h.x, h.dx

for n in (5,6,7,8):
    q=[F(((i+3)**2%17)-7,7) for i in range(n)]
    p=[F(2*i+1,5) for i in range(n)]
    w=[F((i**3+1)%11,3) for i in range(n)]
    table=[]
    for signs in product((1,-1),repeat=n):
        table.append(test(q,[a*b for a,b in zip(p,signs)],F(5,3),F(2,9),w))
    # In-place unnormalized Walsh transform of h and Ah
    for bit in range(n):
        for i in range(1<<n):
            if i & (1<<bit): continue
            j=i+(1<<bit)
            x,y=table[i],table[j]
            table[i]=tuple(a+b for a,b in zip(x,y))
            table[j]=tuple(a-b for a,b in zip(x,y))
    for i,(x,y) in enumerate(table):
        k=bin(i).count('1')
        assert k==1 or x==0
        assert k in (0,2) or y==0
    diag=F(3,7)*sum((w[i]-w[i-1])*p[i]**2 for i in range(n))
    assert table[0][1]==(1<<n)*diag
    print(n, 'sites, sign sectors and gradient identity exact, diagonal',diag)
