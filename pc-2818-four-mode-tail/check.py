"""Exact verifier. Python 3.9 or later, standard library. Run with assertions on."""
from pathlib import Path
from itertools import product
from collections import defaultdict
from math import comb, lcm
from functools import lru_cache
import json

if not __debug__:
    raise RuntimeError("Assertions required")

# Polynomial in x, cos(phi), sin(phi), cos(theta), sin(theta), no circle reduction.
origin=(0,)*5
class P(dict):
    def __add__(self,b):
        d=defaultdict(int,self)
        for i,v in pol(b).items():d[i]+=v
        return P((i,v) for i,v in d.items() if v)
    __radd__=__add__
    def __neg__(self):return P((i,-v) for i,v in self.items())
    def __sub__(self,b):return self+-pol(b)
    def __rsub__(self,b):return -self+b
    def __mul__(self,b):
        d=defaultdict(int)
        for i,s in self.items():
            for j,t in pol(b).items():
                d[tuple(a+b for a,b in zip(i,j))]+=s*t
        return P((i,v) for i,v in d.items() if v)
    __rmul__=__mul__
    def __pow__(self,n):
        assert type(n)==int and n>=0
        z=pol(1)
        for _ in range(n):z=z*self
        return z
    def der(self,j):
        return P((i[:j]+(i[j]-1,)+i[j+1:],v*i[j]) for i,v in self.items() if i[j])

def pol(b):
    if isinstance(b,P):return b
    assert type(b)==int
    return P({origin:b}) if b else P()

x,c,s,a,b=[P({tuple(int(i==j) for i in range(5)):1}) for j in range(5)]
u=2*x-1
def trig(i,v,w):
    assert type(i)==int
    C,S=pol(1),pol(0)
    for _ in range(abs(i)):C,S=C*v-S*w,S*v+C*w
    return C if i>=0 else S

def dt(f):return -b*f.der(3)+a*f.der(4)
def five_L(f):
    return (10*x*(1-x)*s*f.der(0)
           -5*u*(1+2*c)*(-s*f.der(1)+c*f.der(2))
           +5*(x-2*(1-x)*c+2*x*a)*dt(f)+2*x*dt(dt(f)))

def build():
    z=json.loads(Path(__file__).with_name('coeffs.json').read_text())
    H=z['scale']
    assert H==10**6 and len(z['odd'])==2
    F,G=P(),P()
    for i,j,k,v in z['F']:
        assert i>=0 and (i or (j,k)==(0,0))
        F+=v*(x*u**(i-1) if i else 1)*trig(j,c,s)*trig(k,a,b)
    for i,j,k,v in z['G']:G+=v*u**i*trig(j,c,s)*trig(k,a,b)
    O=z['odd'][0]*u+z['odd'][1]*u**3
    # Subtract a margin of 1/100 in both inequalities before verification.
    R=five_L(F)+(10*b-8)*x*F+8*x*H-5*(H//100)*x
    assert R and min(i[0] for i in R)>=1
    Q=P(((i[0]-1,)+i[1:],v) for i,v in R.items())
    W=5*(F+O-H-H//100)+five_L(G)
    return Q,W

def mul(f,g):
    r=[0]*(len(f)+len(g)-1)
    for i,y in enumerate(f):
        for j,z in enumerate(g):r[i+j]+=y*z
    return r

@lru_cache(None)
def bern(d,p):
    # Power to Bernstein. All entries carry the same positive integer factor.
    D=lcm(*(comb(d,j) for j in range(d+1)))
    assert len(p)<=d+1
    return tuple(sum(a*comb(i,j)*(D//comb(d,j)) for j,a in enumerate(p) if j<=i) for i in range(d+1))

@lru_cache(None)
def arc(r,t,m,n):
    # Rotate ((1-z^2),2z)/(1+z^2) by n quarter-turns, 0 <= z <= 1.
    C,S=[1,0,-1],[0,2]
    for _ in range(n):C,S=[-v for v in S],C
    p=[1]
    for v,k in ((C,r),(S,t),([1,0,1],m-r-t)):
        assert k>=0
        for _ in range(k):p=mul(p,v)
    return bern(2*m,tuple(p))

def form(f,p,q):
    d=max(i[0] for i in f)
    m=max(i[1]+i[2] for i in f)
    n=max(i[3]+i[4] for i in f)
    shape=d+1,2*m+1,2*n+1
    z=[0]*(shape[0]*shape[1]*shape[2])
    for (e,r,t,j,k),v in f.items():
        aa=bern(d,(0,)*e+(1,))
        bb=arc(r,t,m,p)
        cc=arc(j,k,n,q)
        for i,y in enumerate(aa):
            if not y:continue
            for l,w in enumerate(bb):
                v0=v*y*w
                if not v0:continue
                idx=(i*len(bb)+l)*len(cc)
                for h,r0 in enumerate(cc):z[idx+h]+=v0*r0
    return shape,z

def halve(z,shape,axis):
    # Midpoint de Casteljau, multiplying both children by 2**degree.
    n=shape[axis]
    stride=(shape[1]*shape[2],shape[2],1)[axis]
    L,R=[0]*len(z),[0]*len(z)
    for i in range(0,len(z),n*stride):
        for j in range(i,i+stride):
            a=z[j:j+n*stride:stride]
            for k in range(n):
                L[j+k*stride]=a[0]<<(n-1-k)
                R[j+(n-1-k)*stride]=a[-1]<<(n-1-k)
                a=[x+y for x,y in zip(a,a[1:])]
    return L,R

def check(f):
    leaves=depth=0
    for p,q in product(range(4),repeat=2):
        shape,z=form(f,p,q)
        stack=[(0,z)]
        while stack:
            h,v=stack.pop()
            if min(v)>0:
                leaves+=1
                depth=max(depth,h)
                continue
            assert h<39 and v[0]>0 and v[-1]>0,(p,q,h)
            stack.extend((h+1,w) for w in halve(v,shape,h%3))
    return tuple(i-1 for i in shape),leaves,depth

if __name__=='__main__':
    for name,f in zip(('Q','W'),build()):
        print(name,'degrees, positive leaves, max binary depth',check(f),flush=True)
    print('Both strict margins above 1/100 certified on the entire compact domain.')
