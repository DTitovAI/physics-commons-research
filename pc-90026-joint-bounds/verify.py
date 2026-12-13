"""PC-90026. All proof constants and polynomial subdivisions are rational."""
from fractions import Fraction as F
from math import comb

class Poly:
    """Rational coefficients, low degree first."""
    def __init__(self, *a):
        b=list(map(F,a))
        while len(b)>1 and b[-1]==0:
            b.pop()
        self.c=tuple(b)
    def __add__(self, v):
        if not isinstance(v, Poly): v=Poly(v)
        a,b=self.c,v.c
        n=max(len(a),len(b))
        return Poly(*(x+y for x,y in zip(a+(0,)*(n-len(a)),b+(0,)*(n-len(b)))))
    __radd__=__add__
    def __neg__(self): return Poly(*[-x for x in self.c])
    def __sub__(self,v): return self+(-v)
    def __rsub__(self,v): return v+(-self)
    def __mul__(self,v):
        if not isinstance(v,Poly): v=Poly(v)
        a=[F(0)]*(len(self.c)+len(v.c)-1)
        for i,x in enumerate(self.c):
            for j,y in enumerate(v.c):
                a[i+j]+=x*y
        return Poly(*a)
    __rmul__=__mul__
    def __pow__(self,m):
        assert m>=0
        a=Poly(1)
        for _ in range(m): a=a*self
        return a

def positive(name,p):
    m=len(p.c)-1
    # Expansion in powers of x after z=(i+(i+1)x)/(16(1+x)).
    X=Poly(0,1)
    cert=[]
    for i in range(16):
        a=Poly(F(i,16),F(i+1,16))
        b=sum(t*(a**j)*((1+X)**(m-j)) for j,t in enumerate(p.c))
        assert len(b.c)==m+1 and min(b.c)>0,(name,i,b.c)
        # Independent expansion of the Bernstein coefficients from monomials.
        for l,y in enumerate(b.c):
            v=sum(t*comb(j,k)*i**(j-k)*(i+1)**k*comb(m-j,l-k)/16**j
                  for j,t in enumerate(p.c) for k in range(j+1) if 0<=l-k<=m-j)
            assert y==v
            cert.append(y/comb(m,l))
    print(name, "degree",m, "positive coefficients",len(cert),"min normalized", min(cert))

def four():
    R=F(1971,500)
    q=1/R
    L=F(".544")
    s=(R-2*L)/4
    assert s>L
    a=L**2+(R-2*L)**2/8-R/3
    b=L*(F(1,2)-3/R**2)-F(1,6)
    assert min(a,b)>0
    print("four: equal-weight gaps",a,b)
    z=Poly(0,1)
    d=(1-z)*F(1,3)
    k=q+d
    L=k*(1+z)
    H=L+k*z**2
    positive("four: first three nodes",F(2,3)-L)
    positive("four: output surplus",(F(1,3)-L*F(1,2))*(k+z*H)-(q-d*F(1,2))*H*(H-L))
    t=z
    assert (((2*t+1)*F(1,3)-t*F(1,2))**2-t*(4-t)*F(1,12)-(1-t)**2*F(1,9)).c==(0,)
    assert R>3 and q<F(1,3) and 3*q+F(2,3)<2
    assert R/2-1-F(1,2)>0
    assert F(1,3)+(R/2-1)*F(2,3)+q/2>1
    assert 0<2-R/2 and q/(2-R/2)>F("8.7")
    assert (1-3*q)*(F("8.7")+q)>2
    print("four: large-diagonal threshold", q/(2-R/2), "smallest-node obstruction",(1-3*q)*(F("8.7")+q))
    print("four: K=1/10 bound",R/11,"previous",F(4,11),"drop",F(4,11)-R/11)

def five():
    R=F(237,50)
    q=F(".47")
    lo,hi=F(".947"),F(".956")
    ratio=(F(1,4)-2*q/3+q*q/2)/(F(1,3)-q+4*q*q/R)
    assert F(1,3)-q+4*q*q/R>0 and ratio>lo
    assert (R-4)*F(3,2)**3>R/4
    for x in (hi,F(3,2)):
        assert R/3-R*x/2+3*x*x/4<0
    print("five: largest node exceeds",ratio,"and is below",hi)
    L,u,v=F(".4296"),F(".493"),F(".9515")
    def g(x):return x**3/3-(u+v)*x*x/2+u*v*x
    assert 0<L<u<lo<v<hi
    assert g(u)>max(g(lo),g(hi))>0 and g(L)>0
    gap=R*(F(1,12)-(u+v)/6+u*v/2)-g(L)-2*g(u)-max(g(lo),g(hi))
    assert gap>F(1,100000)
    print("five: cubic gap",gap)
    for H in (lo,hi):
        gap=L*(H/2-F(1,3)-4*H/R**2+1/(2*R))-H/6+F(1,8)
        assert gap>F(1,100000)
        print("five: first column gap at",H,"is",gap)
    print("five: K=1/10 bound",R/11,"previous",F(4749,11000),"drop",F(4749,11000)-R/11)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("enable assertions")
    four()
    five()
