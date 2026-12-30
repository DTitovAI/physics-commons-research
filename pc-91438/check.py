"""Diagnostics for PC-91438. Python 3.9+ with NumPy. No random sampling."""
from itertools import product
from math import cosh,sinh,exp,sqrt,pi,comb,fsum
import numpy as np

def transfer(m):
    N=4*m*m
    e=exp(-2*m)
    r=sqrt(1-e*e)
    a,b=cosh(r),sinh(r)/r
    def t(word):
        A,B,C,D=1.,0.,0.,1.
        for s in word:
            p,q,x=a+s*b,a-s*b,e*b
            A,B,C,D=p*A-x*C,p*B-x*D,x*A+q*C,x*B+q*D
        return 4/(2+A*A+B*B+C*C+D*D)
    return fsum(map(t,product((-1,1),repeat=N)))/2**N

def peak_words():
    # independently count joint words on each side of the FIRST maximum
    def killed(i,x,y,w):
        v=[int(a==x) for a in range(w+1)]
        for _ in range(i):
            v=[0]+[v[a-1]+v[a+1] for a in range(1,w)]+[0]
        return v[y]
    for n,h,b,j in [(14,3,3,0),(16,4,3,2),(12,3,3,-2)]:
        from collections import Counter
        tab=Counter()
        q=3
        for word in product((-1,1),repeat=n):
            s=[0]
            for a in word:s.append(s[-1]+a)
            if s[-1]!=j or max(s)!=h or min(s)<=-b: continue
            t=s.index(h)
            if q<=t<=n-q:
                tab[tuple(h-s[t+i] for i in range(-q,q+1))]+=1
        assert tab
        for a,obs in tab.items():
            assert min(a[:q])>0 and min(a[q:])>=0
            formula=sum(killed(t-q,a[0],h,h+b)*killed(n-t-q,a[-1]+1,h-j+1,h+b+1)
                        for t in range(q,n-q+1))
            assert obs==formula
        print("first-peak words",n,len(tab),"total paths",sum(tab.values()))

def atom(m):
    n=4*m*m
    def binom(j):
        a=(n+j)//2
        return comb(n,a) if 0<=a<=n else 0
    def kernel(h):
        return sum(binom(2*s*(h+m))-binom(2*m+2*s*(h+m)) for s in range(-6,7))
    return n*(kernel(m+1)-kernel(m))/2**n

q=exp(-2)
c=(1-q)/2
d=sqrt(2/pi)*2*fsum((-1)**(k+1)*k*k*exp(-k*k/2) for k in range(1,16))
def transform(z,cut):
    def arm(start):
        # continuant, last diagonal is one
        a,b=0*z+1,0*z+2
        num=0*z+1
        for i in range(start,cut+1):
            w=np.exp((-c*q**i)*z)
            a,b=b,(1 if i==cut else 2)*b-w*w*a
            num=num*w
        return num/b
    return np.exp(-c*z)*arm(1)*arm(0)

def estimate(cut,order,jmax,kmax):
    # Gauss-Legendre panels; choose transform to avoid rapid oscillations
    x,w=np.polynomial.legendre.leggauss(order)
    t=(np.arange(40)[:,None]+(x+1)/2).ravel()
    weights=np.tile(w/2,40)
    def mean(a):
        if a<=1:
            return np.dot(weights*np.exp(-t),transform((1j*a)*t,cut).real)
        return np.dot(weights*np.sin(t/a),transform(t,cut))/a
    return 2*d*fsum((mean(exp(2*k)/(1+exp(2*j)))-int(k<0))/cosh(j)**2
                     for j in range(-jmax,jmax+1,2) for k in range(-kmax,kmax+1))

if __name__=="__main__":
    for m,target in [(1,.235832617067157),(2,.059219930969182)]:
        val=transfer(m)
        assert abs(val-target)<1.e-12
        print("exact word enumeration, floating transfers",m,"%.14f"%val)
    peak_words()
    print("predicted per-wall atom %.11f"%d)
    for m in (4,8,16,32):
        print("images truncated at 6",m,"%.10f"%atom(m))
    mark=2/(1-q)
    print("mark first moment %.12f"%mark)
    assert abs((1-transform(np.asarray(1.e-6),16))*1.e6-mark)<1.e-5
    low=2*d*(1-mark/4-mark/2*q/(1-q)*(1+8*q*q/(1-q*q)))
    print("sign bound, rounded %.8f"%low)
    a=estimate(10,20,8,13)
    b=estimate(15,32,12,19)
    print("two quadratures (diagnostics only) %.10f %.10f"%(a,b))
    assert abs(a-b)<3.e-6 and b>low>0
# Integer certificate for Section 7, independent of the float results above.
from functools import lru_cache
from math import factorial
SCALE=10**110

class Disk:
    """The complex disk with centre (x+i*y)/SCALE and radius r/SCALE."""
    __slots__=("x","y","r")
    def __init__(self,x,y=0,r=0):
        self.x,self.y,self.r=x,y,r
    def size(self):
        return abs(self.x)+abs(self.y)
    def widen(self,eps):
        return Disk(self.x,self.y,self.r+eps)
    def __add__(self,b):
        return Disk(self.x+b.x,self.y+b.y,self.r+b.r)
    def scale(self,n):
        return Disk(n*self.x,n*self.y,abs(n)*self.r)
    def __sub__(self,b):
        return self+b.scale(-1)
    def div(self,n):
        assert n>0
        return Disk(self.x//n,self.y//n,self.r//n+3)
    def __mul__(self,b):
        x,y,u,v=self.x,self.y,b.x,b.y
        eps=self.size()*b.r+b.size()*self.r+self.r*b.r
        return Disk((x*u-y*v)//SCALE,(x*v+y*u)//SCALE,eps//SCALE+3)
    def inv(self):
        x,y,r=self.x,self.y,self.r
        m=max(abs(x),abs(y))
        assert m>r
        a=SCALE*SCALE
        return Disk(a*x//(x*x+y*y),-a*y//(x*x+y*y),a*r//(m*(m-r))+3)
    def exponential(self):
        assert self.size()+self.r<=256*SCALE
        z=self.div(256)
        v=ONE
        for k in range(60,0,-1):
            v=ONE+(v*z).div(k)
        v=v.widen(3*SCALE//factorial(61)+1)
        for _ in range(8):
            v=v*v
        return v

ONE=Disk(SCALE)
PLUS=Disk(SCALE,SCALE)
MINUS=Disk(SCALE,-SCALE)

def certify():
    s=SCALE
    pi0=Disk(3141592653589795*(s//10**15),0,5*(s//10**15))
    g=sum((ONE.scale(-n*n).div(2).exponential().scale(2*(-1)**(n+1)*n*n)
          for n in range(1,11)),Disk(0)).widen(s//10**22)
    assert g.x>g.r
    dl=Disk(2551566410*(s//10**10))
    dh=Disk(2551566411*(s//10**10))
    for pos in ((g*g).scale(2)-pi0*dl*dl,pi0*dh*dh-(g*g).scale(2)):
        assert pos.x>pos.r
    twice_d=(dl+dh).widen(dh.x-dl.x)
    Q=[ONE.scale(-2*i).exponential() for i in range(17)]
    C=(ONE-Q[1]).div(2)
    grid={l:ONE.scale(l).div(12).exponential() for l in range(-816,49)}

    @lru_cache(None)
    def phi(index):
        if index>48:
            return Disk(0)
        z=(MINUS*grid[index]*C).scale(-1)
        w=[(z*v).exponential() for v in Q]
        def leg(start):
            A,B,prod=ONE,ONE.scale(2),ONE
            for h in range(start,17):
                A,B=B,B.scale(1 if h==16 else 2)-w[h]*w[h]*A
                prod=prod*w[h]
            return prod*B.inv()
        return w[0]*leg(1)*leg(0)

    total=Disk(0)
    for j in range(0,16,2):
        b=ONE+Q[j]
        bj=Q[j].scale(4)*(b*b).inv()
        acc=Disk(0)
        for l in range(-480,49):
            v=PLUS*b*grid[l]
            phis=sum((phi(l+24*k) for k in range(-14,15)),Disk(0))
            acc=acc+v*v.scale(-1).exponential()*phis
        val=(acc.div(12)-ONE.scale(14)).scale(2 if j else 1)+ONE.scale(j)
        total=total+bj*val
    # Only the real part enters. Add all analytic errors before scaling.
    inner=Disk(total.x,0,total.r+s//10**9)
    ans=twice_d*inner
    assert (ans.x-ans.r)*10**8>34537030*s
    assert (ans.x+ans.r)*10**8<34537032*s
    print("integer disk certificate, Section 7: 0.34537030 < limit < 0.34537032")

if __name__=="__main__":
    assert __debug__, "run without -O"
    certify()
