"""Exact marker moments of conditional two-shell mixtures."""
from fractions import Fraction as F
from math import comb
if not __debug__: raise SystemExit('Run with assertions enabled.')
def dot(p,q):
    c=[F(0)]*(len(p)+len(q)-1)
    for i,u in enumerate(p):
        for j,v in enumerate(q): c[i+j]+=u*v
    return c
def mean(p,k=0):
    return sum(F(comb(i+k,(i+k)//2),2**(i+k))*v for i,v in enumerate(p) if not (i+k)%2)
def residual(p,q):return mean(dot(p,q))-mean(p,2)*mean(q,2)/mean([1],4)
z4=[0]*4+[1]
assert residual(z4,z4)==F(5,384)
print('squared quartic remainder',residual(z4,z4))
# L=(1-T4)/2 and R=(1+T4)/2, target z=0
L=[0,0,4,0,-4];R=[1,0,-4,0,4]
for k in [0,1,2,3,4]:
    print('light fraction, marker degree',k,mean(L,k),mean(R,k))
a=b=[1]
for j in range(1,13):
    a=dot(a,L);b=dot(b,R)
    for k in range(4):assert mean(a,k)==mean(b,k)
assert mean(L,4)!=mean(R,4)
def mix(low,high,w):return [high]+[(low-high)*c for c in w[1:]] if w[0]==0 else [low]+[(low-high)*c for c in w[1:]]
def gram(w):
    # Independent rational values stress-test the identity for arbitrary shell kernels.
    G=mix(2,1,w); H=mix(11,3,w)
    return residual(G,G),residual(G,H),residual(H,H)
assert gram(L)==gram(R)
print('12 powers x 4 marker degrees agree; selected light fractions', L[0],R[0])
print('two responses (2,11) (1,3), projected Gram entries',*gram(L))
assert L[0]!=R[0]

# Numerical diagnostics. The inequalities in proof.md are proved analytically.
from math import exp, log, sqrt
from functools import lru_cache
@lru_cache(None)
def special(x):
    # K_j(x)*exp(x), v=sqrt(2*x)*sinh(t/2).
    # Simpson, uniform on [0,10].
    N=320
    step=10/N
    u=v=0.
    for i in range(N+1):
        y=(i*step)**2
        c=1+y/x
        w=(1 if i in (0,N) else 2 if i%2==0 else 4)*exp(-y)/sqrt(2*x+y)
        u+=w*c
        v+=w*(2*c*c-1)
    return u*2*step/3,v*2*step/3
def logh(x):return 2*log(x)+log(special(x)[1])-x
def r(x):
    k,l=special(x)
    return x*k/l
def inv(y):
    a,b=y,y+2
    for i in range(51):
        m=(a+b)/2
        if r(m)<y:a=m
        else:b=m
    return (a+b)/2
def k(x,lam):return exp(-(lam-1)*x)*special(lam*x)[0]/(lam*special(x)[0])
def optimum(lam):
    l,u=.04,60.
    def f(x):return r(x)*k(x,lam)
    for _ in range(65):
        a=(2*l+u)/3
        b=(l+2*u)/3
        if f(a)>f(b):u=b
        else:l=a
    x=(l+u)/2
    return x,1/r(x),f(x)
assert abs(r(1)-0.370441174631418)<1e-11
print('lambda, contact x, b, optimal slope')
for lam in [1.5,2,3]:
    opt,bstar,C=optimum(lam)
    print('%.2f %.6f %.6f %.6f'%(lam,opt,bstar,C))
    def env(b):return C*b if b<=bstar else k(inv(1/b),lam)
    grid=[.1,.3,.7,1,1.25,2,3,5,10,30]
    count=0
    for x in grid:
        for y in grid:
            for s in [.1,.5,.9]:
                b=s/r(x)+(1-s)/r(y)
                assert s*k(x,lam)+(1-s)*k(y,lam)<=env(b)+1e-9
                count+=1
    assert count==300
    # On the linear branch the optimizer sends a second mass to infinity.
    p=bstar/2
    assert env(p)>k(inv(1/p),lam)
    diffs=[]
    for y in [2*opt,10*opt,100*opt]:
        s=(p-1/r(y))/(bstar-1/r(y))
        assert 0<s<1
        diffs.append(env(p)-s*k(opt,lam)-(1-s)*k(y,lam))
    assert diffs[0]>diffs[1]>diffs[2]>0
print('900 mixtures on the envelope test')
# Truncation for illustration only. Index zero has mass one.
J=8
logs=[0.]
for j in range(1,J+1):
    t=8**(j+2)*(1-2**(-j-2))
    x=t*2**(-j)
    logs.append(logs[-1]+logh(2*x)-logh(x))
@lru_cache(None)
def observe(a):
    xs=[a*2.**(-j) for j in range(J+1)]
    fs=[L+logh(x) for L,x in zip(logs,xs)]
    u=max(fs)
    w=[exp(y-u) for y in fs]
    R=sum(p*r(x) for p,x in zip(w,xs))/sum(w)
    return u+log(sum(w)),inv(R)/a
def deficit(a,factor):
    F,m=observe(a)
    return 1-(F-observe(a*factor)[0])/(logh(a*m)-logh(a*factor*m))
print('switch, mass ratio, adjacent deficit, overlapping deficit')
for j in range(1,J+1):
    T=8**(j+2)
    a=T//2
    ratio=observe(T)[1]/observe(a)[1]
    d=deficit(a,2)
    e=deficit(a,4)
    print('%d %.6f %.6f %.6f'%(j,ratio,d,e))
    assert .49<ratio<.51 and 0<d<2**(-j-1) and .30<e<.46
for n in range(6,3*(J+2)):
    a=2**n
    p=observe(2*a)[1]/observe(a)[1]
    q=observe(4*a)[1]/observe(a)[1]
    assert (2/3)*(1-p)-2e-8<=deficit(a,4)<=1-q*q+2e-8


def peak(f):
    a,b=.2,10.
    for i in range(90):
        x=(2*a+b)/3
        y=(a+2*b)/3
        if f(x)<f(y):a=x
        else:b=y
    return f((a+b)/2)
c2=optimum(2.)[2]
old=peak(lambda x:x**4*exp(-x)/(6+6*x+3*x*x+x**3))
asym=peak(lambda x:x**3*special(x)[0]*exp(-x)/2)
print('lambda=2, energy and shell optima %.6f %.6f'%(old,c2))
print('relative reduction %.3f percent'%((1-c2/old)*100))
print('large-lambda coefficient, energy and shell %.6f %.6f'%(128/(3*exp(4)),asym))
assert c2<old and asym<128/(3*exp(4))

# Integer enclosures for the improvement at lambda=2. Proof in review.md.
UNIT=10**24
def up(n,d):
    return (n+d-1)//d
def negexp(num,den):
    assert 0<=num<=80*den and den>0
    d=den<<36
    lo=UNIT-(num*UNIT+d-1)//d
    hi=UNIT-num*UNIT//d+up(num*num*UNIT,2*d*d)
    assert 0<=lo<=hi
    for _ in range(36):
        lo=lo*lo//UNIT
        hi=up(hi*hi,UNIT)
    return lo,hi
def boxes(x):
    assert F(3,2)<=x<=F(16,5)
    # t=j/N, 1<=t<=49. Integrate K_1 and K_2 at once.
    N=256
    low=[0,0]; high=[0,0]
    for j in range(N,49*N+1):
        L,U=negexp(x.numerator*(j*j+N*N),2*x.denominator*j*N)
        coeff=1 if j in (N,49*N) else 4 if j%2 else 2
        for i,(top,bot) in enumerate(((j*j+N*N,2*j*j),(j**4+N**4,2*N*j**3))):
            low[i]+=coeff*(L*top//bot)
            high[i]+=coeff*up(U*top,bot)
    err=F(48*24*16*6,180*N**4)
    return [(F(l,3*N*UNIT)-err,F(h,3*N*UNIT)+err+F(1,10**12)) for l,h in zip(low,high)]
xl,xh=F(15973,10000),F(15979,10000)
def deriv(x):
    (a,b),(c,d)=boxes(x)
    (e,f),(g,h)=boxes(2*x)
    assert min(a,c,e,g)>0
    return 4+x*a/d-2*x*h/e,4+x*b/c-2*x*g/f,(e,f),(c,d)
dl,_,A,B=deriv(xl)
_,dh,_,C=deriv(xh)
assert dl>0 and dh<0
lower=xl*A[0]/(2*B[1])
upper=xh*A[1]/(2*C[0])
assert F(5179,100000)<lower<=upper<F(5187,100000)
z=F(229,100)
oldlower=z**4*F(negexp(z.numerator,z.denominator)[0],UNIT)/(6+6*z+3*z*z+z**3)
assert oldlower>F(5865,100000)
assert 1000*upper<885*oldlower
print("integer bounds: 0.05179 < C_2 < 0.05187, A_2 > 0.05865, reduction > 11.5 percent")


print('diagnostics passed')
