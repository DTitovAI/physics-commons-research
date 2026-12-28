"""Exact tests using integers and Q(sqrt(2)). No packages beyond the standard library."""
from fractions import Fraction as Q
from itertools import product
assert __debug__
class S:
    def __init__(self,a=0,b=0): self.a,self.b=Q(a),Q(b)
    @staticmethod
    def make(x): return x if isinstance(x,S) else S(x)
    def __add__(x,y):
        y=S.make(y)
        return S(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return S(-x.a,-x.b)
    def __sub__(x,y):return x+-S.make(y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        y=S.make(y)
        return S(x.a*y.a+2*x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def __truediv__(x,y):
        y=S.make(y)
        d=y.a*y.a-2*y.b*y.b
        return x*S(y.a/d,-y.b/d)
    def __eq__(x,y):return (x-y).a==(x-y).b==0
    def pos(x):
        if x.b<0: return x.a>0 and x.a*x.a>2*x.b*x.b
        if x.a<0: return 2*x.b*x.b>x.a*x.a
        return x.a>0 or x.b>0
    def __lt__(x,y):return (y-x).pos()
    def __repr__(x):return str(x.a)+' + ('+str(x.b)+') sqrt(2)'
q=S(0,1)
c=4-2*q
r=q-1
b=q+1
assert r*b==1 and (1+r)*(1+r)==2
def w(u):return min(S(2),S.make((1+u)*(1+u)))
def t(u):return max(S(),w(u)/c-1)/u
def lhs(u,v):return t(u)*v+t(v)*u
assert lhs(1,r)==2 and lhs(1,1)<2
assert S(2)/c-1==q/2
grid=[S(Q(i,24)) for i in range(1,25)]+[r,r-S(Q(1,10**15)),r+S(Q(1,10**15)),S(Q(1,10**18))]
assert max(lhs(u,v) for u,v in product(grid,repeat=2))==2
F=((1+b*b)/(1+b))*((1+b*b)/(1+b))
sep=(1+b*b)/2
assert F==4 and F/sep==c
print('pair inequality max on',len(grid)**2,'probes = 2. Bell ratio =',c)
for x,y,z,h in product(range(-3,4),repeat=4):
    assert (x*x+y*y+z*z+h*h)>=2*abs(x*h-y*z)
    # (B J) B^t has zero diagonal and skew off-diagonal entries
    assert (-y*x+x*y,-y*z+x*h,-h*x+z*y,-h*z+z*h)==(0,x*h-y*z,y*z-x*h,0)
    a2=x*x+h*h+2*y*y
    det=x*h-y*y
    k=Q(z+3,7)
    assert 2*a2+4*k*det-(1+k)*(x+h)**2==(1-k)*((x-h)**2+4*y*y)
print('2401 two-by-two block tests passed')
# Independent finite squeezed pair, rotated back, inverse computed on one
# q or p sector. The other sector differs by a sign, cancelling 1/2.
prev=S()
for exponent in [1,2,4,8,16]:
    s=S(Q(1,10**exponent))
    t0=S(1)/s
    a=(s+t0)/2
    off=(t0-s)/2
    det=(1+a)*(b+a)-off*off
    info=((b+a)*(b+a)+b*b*b*b*(1+a)*(1+a)+2*b*b*off*off)/(det*det)
    curr=info/sep
    assert prev<curr<c
    prev=curr
    print('s=1e-'+str(exponent),'ratio approx',round(float(curr.a)+float(curr.b)*2**.5,15))
assert c-prev<S(Q(1,10**14))
