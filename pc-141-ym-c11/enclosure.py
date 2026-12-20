"""Exact SU(3) four-edge score test. Only the Python standard library."""
from fractions import Fraction as Q
from collections import defaultdict,Counter
from math import comb,lcm
from characters import char_series

# h = sum h_ij (X/3)^i (Y/3)^j. The numerical search is not used in verification.
hrows0=[[-433072,193828,-120977,53247,-11023],[-24547,26894,-13310,1386],[-1878,3891]]
c0=Q(42318,10**6)
U=Q(7133,10000)
class Poly(dict):
    def __add__(self,r):
        d=defaultdict(Q,self)
        for k,v in as_poly(r).items():d[k]+=v
        return Poly({k:v for k,v in d.items() if v})
    __radd__=__add__
    def __neg__(self):return Poly({k:-v for k,v in self.items()})
    def __sub__(self,r):return self+(-r)
    def __rsub__(self,r):return -self+r
    def __mul__(self,r):
        d=defaultdict(Q)
        for (i,j),a in self.items():
            for (k,l),b in as_poly(r).items():d[i+k,j+l]+=a*b
        return Poly({k:v for k,v in d.items() if v})
    __rmul__=__mul__
    def __pow__(self,n):
        v=as_poly(1)
        for _ in range(n):v=v*self
        return v
    def diff(self,k):
        return Poly({(i-1+k,j-k):a*(i,j)[k] for (i,j),a in self.items() if (i,j)[k]})
    def subs(self,x,y):
        return sum(a*x**i*y**j for (i,j),a in self.items())
def as_poly(a):
    return a if isinstance(a,Poly) else Poly({(0,0):Q(a)})
X,Y=Poly({(1,0):Q(1)}),Poly({(0,1):Q(1)})
def margin(u,second=False,ring=False):
    assert not (second and ring)
    gamma=Q(829,100) if ring else Q(9)
    if second:
        hrows=[[-35909,-205972,71458],[-24289,15498]]
        c=Q(36875,10**6)
    elif ring:
        hrows=[[-431958,120422,-27866],[-19854,10187]]
        c=Q(50467,10**6)
    else:
        hrows=hrows0
        c=c0
    h=Poly({(i+(r==0),2*r):Q(v,10**6*3**(i+(r==0)+2*r)) for r,row in enumerate(hrows) for i,v in enumerate(row)})
    xx=Q(3,2)+X-X*X*Q(1,2)+Y*Y*Q(1,6)
    yy=Q(3,2)-X+X*X*Q(1,6)-Y*Y*Q(1,2)
    xy=-Y-Q(2,3)*X*Y
    dx,dy=h.diff(0),h.diff(1)
    grad=xx*dx*dx+2*xy*dx*dy+yy*dy*dy
    lap=xx*dx.diff(0)+2*xy*dx.diff(1)+yy*dy.diff(1)-Q(8,3)*(X*dx+Y*dy)
    x=X*Q(1,3)
    leading=u+Q(586,1000)*(x-Q(432,1000))-x*x if second else u-x
    r=c*(leading-(gamma/3)*c*X+lap)-grad
    assert all(j%2==0 for i,j in r)
    # a in [0,1], b in [-1,1], by simultaneous sign reversal.
    a,b=X,2*Y-1
    return Poly({(i,j//2):v for (i,j),v in r.items()}).subs(2*a*b+2*a*a-1,4*(1-a*a)*(b-a)**2)
def bernstein(p):
    m=max(i for i,j in p);n=max(j for i,j in p)
    t=[[sum(p.get((i,j),0)*Q(comb(k,i),comb(m,i)) for i in range(k+1)) for j in range(n+1)] for k in range(m+1)]
    z=[[sum(row[j]*Q(comb(l,j),comb(n,j)) for j in range(l+1)) for l in range(n+1)] for row in t]
    den=lcm(*(v.denominator for row in z for v in row))
    return [[int(v*den) for v in row] for row in z]
def split(v):
    n=len(v)-1; left=[]; right=[]
    for k in range(n+1):
        left.append(v[0]<<(n-k)); right.append(v[-1]<<(n-k))
        v=[x+y for x,y in zip(v,v[1:])]
    return left,right[::-1]
def quarter(z):
    for t in zip(*(split(row) for row in z)):
        for u in zip(*(split(col) for col in zip(*t))):
            yield list(zip(*u))
def prove(z,counts,d=0):
    if all(min(row)>0 for row in z):
        counts[d]+=1
        return
    assert min(z[i][j] for i in (0,-1) for j in (0,-1))>0, 'nonpositive dyadic corner'
    assert d<18
    for sub in quarter(z):prove(sub,counts,d+1)
if __name__=='__main__':
    counts=Counter();z=bernstein(margin(U))
    print('P degrees',len(z)-1,len(z[0])-1)
    prove(z,counts)
    assert sum(Q(v,4**k) for k,v in counts.items())==1
    print('upper',U,'positive Bernstein boxes by depth',dict(sorted(counts.items())))
    try: prove(bernstein(margin(Q(713,1000))),Counter())
    except AssertionError as ex:
        assert str(ex)=='nonpositive dyadic corner'
        print('negative control ok',ex)
    else:raise ArithmeticError('unexpected')

