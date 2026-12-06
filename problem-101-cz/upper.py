"""Exact existence check for the 4096-piece CZ pulse. Python standard library."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from hashlib import sha256
from json import dumps

P = 1 << 144
N = 4096
S0 = F(7611389401236, 10**12)
R = F(1, 10**9)

def require(test):
    if not test:
        raise ValueError("upper-bound check failed")

class I:
    """Closed intervals with numerator endpoints on the common 2^-144 grid."""
    __slots__ = ("l", "h")
    def __init__(self, l, h):
        self.l, self.h = l,h
    def __neg__(x):
        return I(-x.h, -x.l)
    def __add__(x,y):
        return I(x.l+y.l, x.h+y.h)
    def __sub__(x,y):
        return I(x.l-y.h, x.h-y.l)
    def __mul__(x,y):
        if type(y) is int:
            a,b=x.l*y,x.h*y
            return I(min(a,b),max(a,b))
        z=(x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return I(min(z)//P, -((-max(z))//P))
    def __truediv__(x,y):
        require(type(y) is int and y>0)
        return I(x.l//y,-((-x.h)//y))
    def mag(x):
        return F(max(-x.l,x.h),P)

def interval(x):
    q=F(x)*P
    return I(q.__floor__(), q.__ceil__())

O=interval(0)
ONE=interval(1)
zero=(O,O)
one=(ONE,O)

def trig(x,k=1):
    """Return cos(sqrt(k)*x), sin(sqrt(k)*x)/sqrt(k)."""
    require(k in (1,2) and k*x.mag()**2 <= 1)
    r=x*x*k
    c=s=ONE
    for j in range(19,0,-1):
        c=ONE-(r*c)/(2*j*(2*j-1))
        s=ONE-(r*s)/(2*j*(2*j+1))
    require(P < factorial(39))
    tail=I(-1,1)
    return c+tail,x*s+tail

def bar(z):
    return z[0],-z[1]

def plus(z,w):
    return z[0]+w[0],z[1]+w[1]

def diff(z,w):
    return z[0]-w[0],z[1]-w[1]

def mul(z,w):
    return z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0]

def times(z,r):
    return z[0]*r,z[1]*r

def step(a,e,c,v,k):
    # Matrix on (a,e), with e=i b/sqrt(k) and v=u sin(sqrt(k)*h)/sqrt(k).
    return diff(times(a,c),times(mul(v,e),k)),plus(mul(bar(v),a),times(e,c))

def propagate(k,drive,duration):
    c,s=trig(duration/(2*N),k)
    ct=-(s*k)/(2*N)
    st=c/(2*N)
    a,e=one,zero
    deriv=[(zero,zero)]*3
    for j,u in enumerate(drive):
        v=times(u,s)
        iv=(-v[1],v[0])
        jac=((ct,times(u,st)),(O,times(iv,interval(F(2*j+1-N,2*N)))),
             (O,times(iv,1 if 2*j>=N else -1)))
        for i,(dc,dv) in enumerate(jac):
            g,h=step(*deriv[i],c,v,k)
            dg,dh=step(a,e,dc,dv,k)
            deriv[i]=plus(g,dg),plus(h,dh)
        a,e=step(a,e,c,v,k)
    return a,e,deriv

def check():
    raw=Path(__file__).with_name("angles.txt").read_bytes()
    q=list(map(int,raw.split()))
    require(len(q)==N//2 and all(abs(x)<10**12 for x in q))
    def enclose(radius):
        # The real phases are antisymmetric for each parameter triple.
        # A wider interval can be used independently at each step.
        dx=I(interval(-radius).l,interval(radius).h)
        time=interval(S0)+dx
        half=[trig(interval(F(n,10**12))+dx*interval(1+abs(F(2*j+1-N,2*N))))
              for j,n in enumerate(q)]
        drive=half+[bar(u) for u in reversed(half)]
        a,e,d=propagate(1,drive,time)
        b,f,g=propagate(2,drive,time)
        aa=mul(bar(a),bar(a))
        relation=mul(b,aa)
        fun=[e[0],f[0],relation[1]]
        J=[[x[1][0] for x in d],[x[1][0] for x in g],[]]
        for (da,_),(db,_) in zip(d,g):
            dr=plus(mul(db,aa),times(mul(mul(b,bar(a)),bar(da)),2))
            J[2].append(dr[1])
        return fun,J,relation[0]
    fun,_,_=enclose(F(0))
    _,J,branch=enclose(R)
    Q=[[-184546,232566,13081],[208381,256370,113443],[-45996,-38773,15589]]
    def dot(r,z):
        return sum((v*b for v,b in zip(z,r)),O)/100000
    beta=max(dot(row,fun).mag() for row in Q)
    defect=max(sum((interval(int(i==j))-dot(row,col)).mag()
                   for j,col in enumerate(zip(*J))) for i,row in enumerate(Q))
    qnorm=max(F(sum(map(abs,row)),100000) for row in Q)
    require(S0-R>0 and S0+R<8)
    lip=defect
    require(beta<F(5,10**13) and lip<F(4,10**5) and beta+lip*R<R)
    require(F(branch.h,P)<F(-99999,100000))
    require(S0+R < F(761139,100000))
    print(dumps(dict(pieces=N,angles_sha256=sha256(raw).hexdigest(),
        center=str(S0),radius=str(R),inverse_norm=str(qnorm),
        branch_upper_display=float(F(branch.h,P)),correction_upper_display=float(beta),
        contraction_upper_display=float(lip),duration_strictly_below="7.61139",
        exact_existence=True),indent=2))

if __name__=="__main__":
    check()
