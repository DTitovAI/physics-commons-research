"""Rational certificates for PC-90386. Run Python 3 with assertions enabled."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache

assert __debug__
def q(s):
    return Q(str(s))
a,b = q('5.36932'),q('9.89897')
outer_a,outer_b = q('5.36931'),q('9.89898')
D=b-a
w=D/2
E=q('0.00223')
target=q('0.67545')
P=10**24

def floor_scaled(x):
    return x.numerator*P//x.denominator

def root(x,up=0):
    return Q(isqrt(x.numerator*P*P//x.denominator)+up,P)

def lowseries(x):
    # 2 atanh(x), 0 <= x <= 1/3, fixed-point lower bound
    assert 0<=x<=Q(1,3)
    v=floor_scaled(x)
    r=v*v//P
    total=0
    for j in range(22):
        total+=v//(2*j+1)
        v=v*r//P
    return Q(2*total,P)
ln2=lowseries(Q(1,3))
@lru_cache(maxsize=None)
def log(x):
    x=Q(x)
    assert Q(1,4096)<=x<=4096
    j=0
    while x>=2:
        j+=1
        x/=2
    while x<1:
        j-=1
        x*=2
    return j*ln2+lowseries((x-1)/(x+1))

tiny=Q(1,10**17)
def logmean(A,B):
    u=B/A
    assert abs(u)<=Q(1,10)
    return log(A)-sum((-u)**k/(k*(2*k+1)) for k in range(1,10))
def T(x):
    return x+E*(x-a)*(b-x)
def slope(x):
    return 1+E*(a+b-2*x)
def run_lower():
    L=[13506,12750,12075,11468,10921,10424,9973,9560,9182,8834,8513]
    R=[5193,5047,4913,4789,4675,4569,4470,4377,4290,4208,4131]
    assert max(abs(l-r) for l,r in zip(L,L[1:]))<=760
    assert max(abs(l-r) for l,r in zip(R,R[1:]))<=150
    n=2000
    for i in range(n+1):
        t=Q(i,n)
        j=min(9,int(10*t))
        def interp(arr):
            return (arr[j]+(arr[j+1]-arr[j])*(10*t-j))/100000
        l,r=interp(L),interp(R)
        x=a+w*t
        c,d=T(x),T(x+w)
        A,B=c+l,d-r
        G=logmean(c,l)+logmean(d,-r)
        H=logmean(d+c,l-r)
        U=log(4)+2*G-H-logmean(d-c,-r-l)
        F=log(4)+2*G-2*H
        err=Q(1,10**9)
        assert F-err-target*(U+err)>Q(1,100000)
        Z=(D*slope(x)/(2*(U-err)))**2
        upper=q('0.996')
        assert all(Z*2*B*B < upper*l*h*(B*B-h*h) for h in (c,A))
        assert Z*(2*d*A/B)**2 < upper*r*(B*B-A*A)*(B+d)
    assert Q(12,2*n)<1-upper
    assert Q(12,8*n*n)<Q(1,100000)
    assert F-2*log(4) < target*U  # wrong sign of the normalization must fail
    print('2001 endpoints, both squared density tests below 0.996, objective margin above 1e-5')
    print('full design problem, constructive lower bound 0.67545')

def capbound(c,d,L,R,density):
    """Corrected strip test using Zhang and Cui's Green-kernel repair, review 3447."""
    y1=1/c**2
    e,f=c+L,d-R
    l,r=1/f**2,1/e**2
    assert 1<c<=e<f<=d
    H=log(4*(1-y1*y1)/(r-l))
    F=-2*log((1/f+1/e)/2)
    assert H-tiny>4 and F-2*tiny>0
    lo=(F-2*tiny)/(H+tiny)
    hi=(F+2*tiny)/(H-tiny)
    assert lo+e/f>1
    if L==R==0:
        return hi  # original uncapped calculation
    assert density>0 and c*c+(lo-1)*e*f>0
    avg=(l+r)/2
    gain=y1*(lo*(y1-avg)+avg-1/(e*f))
    assert gain>0 and y1>=avg
    # Bound the smooth factor from above and integrate 1-s^2 exactly.
    N=4096
    total=0
    for left,h in [(True,L),(False,R)]:
        if not h:
            continue
        factor=4*density*h*root(h,1)
        for j in range(N):
            a,b=Q(j,N),Q(j+1,N)
            u,v=(e-h*b*b,e-h*a*a) if left else (f+h*a*a,f+h*b*b)
            den=u*root((u+e)*(u+f)*(f-e+h*a*a))
            assert den>0
            weight=(b-a)*(1-(a*a+a*b+b*b)/3)
            term=weight*factor*(v*v+(hi-1)*e*f)/den
            total+=floor_scaled(term)+1
    return (hi+Q(total,P))/(1+gain/(2*(log(d)+tiny)))

def run_upper():
    def lab(x,up):
        h=2*root(Q(x+1,x+16),up)
        return (1+h)/(1-h)
    assert outer_a<lab(1,0)<=lab(1,1)<a<b<lab(2,0)<=lab(2,1)<outer_b
    assert Q(1,1)/D/slope(b)<q('0.235')
    assert q('0.989') < slope(b) < slope(a) < q('1.011')
    assert Q(1011,989)*w/a < q('0.434')
    assert log(2)-tiny>q('1.92')*(log(q('1.434'))+tiny)
    assert Q(989,1011)*(a+q('0.989')*w)/(a+q('1.011')*w)>q('0.96')
    m=q('7.647')
    cap=q('0.235')
    bound=q('0.67627')
    assert 1/(b-outer_a-q('0.12'))<cap
    assert Q(1,2)/(b-m-q('0.075'))<cap
    left=capbound(outer_a,m,q('0.12'),q('0.04'),cap)
    right=capbound(m,outer_b,q('0.075'),Q(0),cap)
    assert left<q('0.6762692')<bound and right<q('0.6762662')<bound
    print('Corrected Green test: left < 0.6762692, right < 0.6762662')
    assert bound-target<=Q(1,1000)
    print('restricted continuum optimization, upper bound 0.67627, enclosure width 0.00082')
    m=Q(1,1)/root(q('0.0171734'))
    assert max(capbound(outer_a,m,Q(0),Q(0),0),
               capbound(m,outer_b,Q(0),Q(0),0))<q('0.67814')
    print('unrestricted split upper bound 0.67814, remaining width 0.00269')
    m=q('7.63205')
    for c,d in [(a,m),(m,b)]:
        H=log(4/(1/c**2-1/d**2))
        F=-2*log((1/c+1/d)/2)
        assert H-tiny > 2
        assert F-2*tiny > q('0.67804')*(H+tiny)
    print('two extreme halves alone cannot certify an upper bound below 0.67804')
run_lower()
run_upper()
