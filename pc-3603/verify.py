"""Rational interval enclosure of (1), followed by separate numerical diagnostics."""
import cmath
from fractions import Fraction as F
from math import isqrt,pi
if not __debug__:
    raise RuntimeError("Enable assertions")
S=1<<160
def down(x):
    return F((x*S)//1,S)
def up(x):
    return -down(-x)
class I:
    def __init__(self,lo,hi=None):
        self.l=down(F(lo))
        self.h=up(F(lo if hi is None else hi))
        assert self.l<=self.h
    def __add__(self,o):
        o=box(o)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self): return I(-self.h,-self.l)
    def __sub__(self,o): return self+(-box(o))
    def __rsub__(self,o): return box(o)+(-self)
    def __mul__(self,o):
        o=box(o)
        t=[a*b for a in (self.l,self.h) for b in (o.l,o.h)]
        return I(min(t),max(t))
    __rmul__=__mul__
    def inv(self):
        assert self.l>0
        return I(1/self.h,1/self.l)
    def __truediv__(self,o): return self*box(o).inv()
    def __rtruediv__(self,o): return box(o)*self.inv()
    def root(self):
        def lower(x):
            assert x>=0
            return F(isqrt((S*S*x)//1),S)
        ans=I(lower(self.l),lower(self.h)+F(1,S))
        assert ans.l**2<=self.l and ans.h**2>=self.h
        return ans
def box(x): return x if isinstance(x,I) else I(x)
def atan(x):
    x=box(x)
    assert x.l>0
    for _ in range(3):
        x=x/(1+(1+x*x).root())
    assert x.h<F(1,4)
    a=I(0)
    mon=x
    for n in range(32):
        a=a+(-1)**n*mon/(2*n+1)
        mon=mon*x*x
    # The first omitted term is positive.
    return 8*(a+I(0,mon.h/65))
PI=4*atan(1)
assert F(314159265358979323846,10**20)<PI.l<PI.h<F(314159265358979323847,10**20)
def fmti(x,n=8):
    return str(x//(10**n))+'.'+str(x%(10**n)).zfill(n)
def cert(r,i):
    er=1+I(r)
    im=I(i)
    modulus=(er*er+im*im).root()
    c=((1+er/modulus)/2).root()
    M=modulus if modulus.l>1 else 1/modulus
    assert M.l>1
    alpha=4*c*atan(1/M.root())/PI
    beta=2*atan(2*c*M.root()/(M-1))/PI
    assert 0<alpha.l<=alpha.h<beta.l<=beta.h<1
    L,U=1-beta,1-alpha
    assert L.h-L.l<F(1,10**34) and U.h-U.l<F(1,10**34)
    return fmti((L.l*10**8)//1),fmti(-((-U.h*10**8)//1))
rows=[('-13.4','0.3','0.99524437','0.99573983'),('4','0.1','0.46462230','0.46463326'),
      ('5','0.1','0.50653855','0.50654464'),('12','0.1','0.65553227','0.65553275')]
for r,i,l,h in rows:
    a,b=cert(r,i)
    assert (a,b)==(l,h)
    print('chi = '+r+' + '+i+' i:  '+a+' < t_star < '+b)
assert cert('4','0.1')[1]<'0.50000000'<cert('5','0.1')[0]
print('Exact dyadic interval checks passed, including the quartic threshold.')

# Floating point checks do not enter the interval proof.
def angular(eps):
    hi,lo=sorted([1+0j,1/eps],key=abs,reverse=True)
    q=cmath.sqrt(lo/hi)
    z=4*cmath.atan(q)/pi
    assert 0<z.real<1
    alpha=z*pi/4
    c,s=cmath.cos(alpha),cmath.sin(alpha)
    assert abs(c-s/q)<1e-10
    assert abs(hi*s-lo*c/q)<1e-10*(1+abs(hi))
    # Transfer around four full quadrants on the pair (field, flux / z).
    u,v=1,0
    for a,d in [(hi,1),(lo,2),(hi,2),(lo,2),(hi,1)]:
        C,S=cmath.cos(d*alpha),cmath.sin(d*alpha)
        u,v=C*u+S*v/a,-a*S*u+C*v
    assert abs(u-1)+abs(v)/(1+abs(hi))<1e-8
    rh=max(abs(eps),1/abs(eps))
    alt=(2/pi)*cmath.atan(2*cmath.cos(cmath.phase(eps)/2)*rh**.5/(rh-1)).real
    assert abs(alt-z.real)<1e-11
    # Bilinear angular normalization using integrals of cos^2 and sin^2.
    N=4*(hi*(pi/8+cmath.sin(2*alpha)/(4*z))+lo/q**2*(pi/8-cmath.sin(2*alpha)/(4*z)))
    assert abs(N-pi*hi)<1e-10*abs(hi)
epsilons=[1+complex(float(r),float(i)) for r,i,_,_ in rows]
epsilons += [rho*cmath.exp(1j*angle) for rho in (.08,.35,.7,.93,1.07,1.3,4.,10.,70.) for angle in (.01,.3,.8,1.6,2.,2.7,3.)]
for e in epsilons: angular(e)
print('Independent angular transmission, full turn and normalization checks:',len(epsilons))
# Bilinear, not Hermitian. (1,i) has zero dot product with itself.
pairs=[((1,1j),(1,1j)),((1,0),(0,1)),((2-1j,3+2j),(-3-2j,2-1j))]
for (a,b),(c,d) in pairs:
    assert a*c+b*d==0
    assert a*c-b*d!=0 or a*d+b*c!=0
print('Three orthogonal-gradient examples detected by the second variation.')
