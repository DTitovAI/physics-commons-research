"""Local verification of the new finite inequalities for PC-90441.
Python 3.9+, standard library. No external data or calls.
Inputs from the cited endpoint theorem are premises, not re-proved here.
All decimal constants are strings, all endpoints are rounded outward.
"""
from math import isqrt, factorial, comb
from fractions import Fraction as Q
S = 10**98
def up(x, y):
    return -((-x)//y)
def raw(a, b):
    r = object.__new__(I)
    r.a, r.b = a, b
    assert a <= b
    return r
class I:
    def __init__(self, x):
        assert not isinstance(x, float)
        v = Q(x)*S
        self.a, self.b = v.__floor__(), v.__ceil__()
    def __add__(self, y):
        y=i(y)
        return raw(self.a+y.a, self.b+y.b)
    __radd__=__add__
    def __neg__(self):
        return raw(-self.b,-self.a)
    def __sub__(self, y):
        return self+(-i(y))
    def __rsub__(self, y):
        return i(y)+(-self)
    def __mul__(self, y):
        y=i(y)
        p=[a*b for a in (self.a,self.b) for b in (y.a,y.b)]
        return raw(min(p)//S,up(max(p),S))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=i(y)
        assert y.a>0
        return self*raw(S*S//y.b,up(S*S,y.a))
    def __rtruediv__(self,y):
        return i(y)/self
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if not n: return i(1)
        p=self**(n//2) if n>1 else i(1)
        return p*p*self if n%2 else p*p
    def __abs__(self):
        return raw(0 if self.a<=0<=self.b else min(abs(self.a),abs(self.b)),max(abs(self.a),abs(self.b)))
    def __lt__(self,y):
        return self.b < i(y).a
    def __gt__(self,y):
        return i(y).b < self.a
    def show(self):
        # Display only. All decisions above are integer comparisons.
        return '%.9g'%((self.a+self.b)/(2*S))
def i(x):
    return x if isinstance(x,I) else I(x)
def span(a,b):
    return raw(i(a).a,i(b).b)
def upper(x):
    return raw(x.b,x.b)
def sq(x):
    x=i(x)
    assert x.a>=0
    return raw(isqrt(S*x.a),isqrt(S*x.b)+1)
def atan_inv(n):
    t=[Q((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(51)]
    return span(sum(t[:-1]),sum(t))
pi=16*atan_inv(5)-4*atan_inv(239)
def em(x):
    # Alternating Taylor bounds on exp(-x/1024) followed by powers.
    x=i(x)
    assert x.a>=0 and x<1024
    t=[(-x/1024)**j/factorial(j) for j in range(23)]
    return span(sum(t[:-1]),sum(t))**1024
assert __debug__, "Use Python without -O"

# The scale of z is fixed by the zeroth Hermite coefficient = 1.
# Rounded ratios c[2*k]/c[0] in Zhang and Cui, #3478, submission/trial.json.
z=[0]+[i(Q(n,10**8)) for n in [-4074703,-2054834,-368473,-107741,47888,17673,23121,6800]]
A=span('.47234','.47236')
E=i('.020373')
dz=i('.000000006')
low=sum(8*k*(abs(z[k])-dz)**2 for k in range(1,9))
high=sum((abs(v)+dz)**2 for v in z[1:])
assert high+(E*(1+E/(8-E))-low)/72 < i('.046')**2
tail=sq(E*(1+i('.046')**2)-low)
zk=tail+sq(8*36)*dz
zerr=tail/sq(72)+sq(8)*dz
assert zerr<'.00012' and zk<'.001'
assert sq(E*(1+i('.046')**2))/A<'.304'
assert 1/A*sq((i('.46895758455')-i('.00000000005'))**2)>'.9927'
assert (span('.1104286819','.1104286821')/2)/A < '.1170'
assert (span('.1104286819','.1104286821')/2)/A > '.1168'
# Use the tighter published potential norm for its remaining components.
Ahi=i('.4723486644')
assert sq(Ahi**2-i('.4689575845')**2-(i('.1104286819')/2)**2)/A<'.0254'
def lag2(v):
    return 1-2*v+v**2/2
def fourier2(j,k):
    a=pi*(j*j+k*k)
    return em(a)*lag2(2*a)
def residualZ(j,k):
    a=pi*(j*j+k*k)
    tot=i(1)
    # Real part for each 4k term. All z coefficients are real.
    re,im=1,0
    for n in range(1,33):
        re,im=j*re-k*im,j*im+k*re
        if n%4==0:
            tot+=2*z[n//4]*re*(2*pi)**(n//2)/sq(factorial(n))
    return -em(a)*tot
def orbit(j,k):
    return 4 if k in (0,j) else 8
# Outside max(|j|,|k|)<=8 every individual amplitude here is
# bounded by exp(-pi*(j*j+k*k)/2), see proof. l1 tail < 1e-48.
tiny=i('1e-47')
assert 100*em(pi*81/2)<tiny
shells=[(j,k) for j in range(1,9) for k in range(j+1)]
assert sq(1+sum(orbit(j,k)*em(pi*(j*j+k*k)) for j,k in shells)+tiny)<'1.087'
assert sq(1+sum(orbit(j,k)*abs(fourier2(j,k)) for j,k in shells)+tiny)<'1.69'
D=sq(sum(orbit(j,k)*em(2*pi*(j*j+k*k)) for j,k in shells)+span(0,tiny))
assert D>'.0865' and D<'.08651'
R1,R2=2*em(pi),2*em(2*pi)
Z1,Z2=2*residualZ(1,0),2*residualZ(1,1)
remainder=lambda fun:sq(sum(orbit(j,k)*abs(fun(j,k))**2 for j,k in shells if j>=2))+tiny
Rr=remainder(lambda j,k:em(pi*(j*j+k*k)))
Zr=remainder(residualZ)
err=2*i('1.087')*zerr
assert Z1+err<'.00006' and Z1-err>'-.0005'
assert Z2+err<'.00216' and Z2-err>'.00156'
assert Rr+Zr+err<'.00125'
assert R1-i('.00006')>'.0863' and R1+i('.0005')<'.08694'
assert R2-i('.00216')>'.00156' and R2<'.003736'
assert sq(i('.08694')**2+i('.003736')**2+i('.00125')**2)<'.0871'
assert sq(i('.003736')**2+i('.00125')**2)/i('.0863')<'.046'
assert i('.00156')/i('.0871')>'.0179'
assert sq(i('.0073')**2+(i('.117')-i('.0179'))**2+(i('.0254')+i('.00125')/i('.0863'))**2)<'.108'
print('endpoint truncation L2, energy bounds',zerr.show(),zk.show())
print('first two defect components for rounded z and remaining norm',Z1.show(),Z2.show(),Zr.show())
# K^{-1/2}(L z/A - F h_2 / sqrt(8)).
def F2(n):
    assert n%4==2
    b=2*pi
    return 2*em(pi)*sq(i(2)/factorial(n))*b**((n-2)//2)*(n*(n-1)//2-n*b+b*b/2)
def z0(n):
    return z[n//4] if n<=32 else 0
def Lz(n):
    return sq(n*(n-1))*z0(n-2)+sq((n+1)*(n+2))*z0(n+2)
fn=1+fourier2(2,0)+2*fourier2(1,1)
assert F2(2)>'.70' and fn-F2(2)**2<i('.90')**2
# Only the upper endpoint is needed for the tail.
remF=upper(fn-sum(F2(n)**2 for n in range(2,35,4)))
v0=sq(sum(abs(Lz(n)/A-F2(n)/sq(8))**2/(2*n) for n in range(2,35,4))+remF/(8*76))
v1=v0+i('1.173')*zk/A
assert v1<'.362'
print('reference dual residual upper bound',v1.show())

# Direction from the secant, complement, sector inequalities.
r=i('.176')
assert (i('1.121')*i('.046')+i('1e-9'))<'.052'
assert i('.052')**2/i('6.8')<'.00041'
assert i('.046')+sq(i('.108')**2+i('.00041')/2/(i('.472')*i('.0863')))<r
assert sq((i('.0871')*i('.108')**2/2+i('.00041')/(4*i('.472')))/(i('.82')*i('.472')))<'.044'
def variation(h):
    return sq(sq(2*pi*h)+pi*h/2)
def l4(h):
    return sq(sq(1+sq(2*pi*h)+pi*h/2))
assert l4(9)/sq(8)<'.78' and l4(5)/2<'.98'
assert (sq(i(3)/2)+sq(i(5)/4))/2<'1.173'
assert (i('.70')/4+i('.215'))*(i('.215')-i(2)/12)>i('.90')**2/48
assert i('.473')*(i('.215')+r*variation(5)/4)+i('.042')/4<'.20'
assert (i('.473')*(2+r*variation(9))+i('.042'))/8<'.18'
assert i('.473')*r*variation(i('4.2'))<i('.13')*i('2.8')
assert i('.87')*i('2.8')-i('.946')-1-E>'.4'

# Squeezed Gaussian bounds. Term k has amplitude
# b_k u^k on order 2k. Tail square ratios after steps of two <= u^4.
qmin=sq(i(8)/9)
v=1/(1+qmin)
U=v/3
g=U**4
def b(k):
    return sq(comb(2*k,k))/2**k
def moments(z0,k):
    return z0**2/(1-g),z0**2*((1+4*k)/(1-g)+8*g/(1-g)**2)
def fourth(n,h):
    return sq(sq(n**2+n*sq(2*pi*n*h)+pi*n*h/2))
en,eh=moments(b(2)*v**2,2)
on,oh=moments(b(3)*v*U**2,3)
d=(v-i(1)/2)/sq(2)
assert sq(on+d*d)<'.014' and fourth(on+d*d,oh+5*d*d)<'.040'
assert sq(en)<'.164' and fourth(en,eh)<'.37'
assert v**2/2+on+en/9<'.137' and U<'.172'
assert sq(v**2/2+on)<'.365'
print('squeeze bounds for even and odd powers',sq(en).show(),sq(on+d*d).show())
# Symmetric axial gain. Polynomial inequality on [0,.061].
def mul(f,h):
    p=[i(0)]*(len(f)+len(h)-1)
    for j,a in enumerate(f):
        for k,c in enumerate(h):
            p[j+k]+=a*c
    return p
def add(f,h):
    return [(f[k] if k<len(f) else 0)+(h[k] if k<len(h) else 0) for k in range(max(len(f),len(h)))]
zmax=i('.061')
assert 1/qmin-1<zmax
cosh=[i(1)]
sqr=[0,2*pi**2,pi**2]
cosh=add(add(cosh,mul([i(1)/2],sqr)),mul([i(1)/24],mul(sqr,sqr)))
poly=mul([2*em(pi)],mul([1,2,1],add([-1],mul([1,-pi,pi**2/2,-pi**3/6],cosh))))
poly=add(poly,[0,i('-.58'),i('-.29')])
assert poly[0].a<=0<=poly[0].b # exactly 0 algebraically
assert poly[1]>0 and poly[2]-sum(abs(a)*zmax**(k-2) for k,a in enumerate(poly) if k>=3)>0
# t/s <= 3 log(2)/2. exp(.694)>2.
assert em(i('.694'))<'.5' and i('1.041')**2/2<'.55'
other=4*(i('.55')*2*pi*em(2*pi))**2
for j,k in shells:
    if j<2: continue
    a=pi*(j*j+k*k)/sq(2)
    other+=orbit(j,k)*(i('.55')*(a*a+a)*em(a))**2
assert sq(other)+i('1e-25')<'.021'
assert (i('.29')*(1-r*r/2)-r*i('.021'))>'.281'
assert (i('.29')*R1-i('.021')*sq(R2**2+Rr**2))/D>'.28'
print('nonaxial variation bound',sq(other).show())
# Final Schur estimate. v1 from above can be replaced by .359.
assert v1<'.359'
assert 1/sq(8)<'.354' and i('1.087')/sq(8)<'.385'
for lo,hi in [('0','.2'),('.2','.5'),('.5','.8'),('.8','1')]:
    a=i('.473')*i(hi)
    B=1-i('.20')*i(hi)
    C=1-i('.18')*i(hi)
    T=i('.391')
    if lo=='0':
        p=i('.385')/C
        ref=i('1.173')*p+i('2.087')*i('.365')/2
    else:
        e=i('.044')*sq(1/i(lo)-1)
        p=i('.304')+e
        ref=i('.359')+i('1.173')*e+i('.087')*i('.354')/2+i('2.087')*i('.014')/2
    Rm=ref+r*(i('1.69')*i('.354')/2+i('.98')*i('.040'))
    Rp=i('.172')*p/8+(i('2.087')*i('.164')/sq(8)+r*i('.78')*i('.37'))/3
    diag=i('.281')-i('.087')*i('.137')-2*a*p*(i('2.087')*i('.164')/sq(8)+r*i('.78')*i('.37'))
    cost=a*(C*Rm**2+2*T*Rm*Rp+B*Rp**2)/(B*C-T*T)
    print('fraction',lo,hi,'p, r-, r+, lower, loss, margin',*(j.show() for j in [p,Rm,Rp,diag,cost,diag-cost]))
    assert diag-cost>'.010'
# Far aspects and threshold test constants
assert 2*em(4*pi)/(1-em(5*pi))<'.000008'
assert ((1+2*em(pi)+i('.000008'))**2-1)/D<'2.1'
assert 1+2*em(pi)+8*em(4*pi)<i('1.087')
assert i('.28')/100-i('.0001')*9>'.001'
assert i('.01')-9*i('.0001')>'.009'
e=i('.0001')
a=i('.020373')
c=em(pi/sq(2))
k=sq(2)*(1+c)/4
assert D*(1+e/a)+1/(4*(D/a-k))<sq(2)*c


# Second way to form the F column via a coherent-state recursion.
# D(r)|2> = (a^dagger-r)^2 D(r)|0>/sqrt(2) for real r.
# The four rotations project it onto the minus sector and multiply by 2.
coherent=[em(pi)]
for n in range(1,35):
    coherent.append(coherent[-1]*sq(2*pi/n))
def column2(n):
    return sq(2)*(sq(n*(n-1))*coherent[n-2]-2*sq(2*pi*n)*coherent[n-1]+2*pi*coherent[n])
for n in range(2,35,4):
    assert abs(column2(n)-F2(n))<'1e-30'
# Negative control: removing 1/sqrt(8) in the squeeze derivative fails.
bad=sq(sum(abs(Lz(n)/A-column2(n))**2/(2*n) for n in range(2,35,4)))
assert bad>'.5'
print('negative control without squeeze factor exceeds .5',bad.show())
# Norm bound after the form-diagonalizing change of vector.
assert i('.473')/3/2/i('.409')<'.194'
assert sq(1+i('.137')/9)+i('.4')*i('.473')/sq(8)+i('.194')<'1.4'
assert sq(i('.910')**2+i('.066')**2)<1
assert i('.002')*i('.0045')/i('1.041')**4>'0.000001'
print('PASS')

