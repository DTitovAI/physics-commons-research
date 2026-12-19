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
    y0,y1=1/d**2,1/c**2
    l,r=1/(d-R)**2,1/(c+L)**2
    H=log(4*(1-y1*y1)/(r-l))
    F=-2*log((1/(d-R)+1/(c+L))/2)
    assert H-tiny>4
    beta=(F+2*tiny)/(H-tiny)
    assert (F-2*tiny)/(H+tiny)+(c+L)/(d-R)>1
    loss=0
    N=256
    for left in (False,True):
        width=(l-y0 if left else y1-r)/N
        if width==0:
            continue
        for j in range(N):
            z=l-(j+1)*width if left else r+j*width
            h=(j+1)*width
            slope_factor=1/((c+L)*(d-R)*z)+beta-1
            assert slope_factor>0
            loss+=width*density*slope_factor*root(h/(r-l),1)*root(1/z,1)**3
    return beta+loss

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
    assert capbound(outer_a,m,q('0.12'),q('0.04'),cap)<bound
    assert capbound(m,outer_b,q('0.075'),Q(0),cap)<bound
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
