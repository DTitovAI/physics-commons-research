"""Integer cut certificate for the eight-sector protocol. Python 3.10+."""
from bisect import bisect_left, bisect_right
from itertools import accumulate
from functools import lru_cache
from math import isqrt
from collections import Counter
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
S = 10**8
N = 32
M = 8*N
# radians expressed as multiples of pi/M. Alice is in [0,pi/2].
C = 26*S//100
LO, HI = 314159265, 314159266
PAD = S//100
def up(a,b):
    return (a+b-1)//b
@lru_cache(None)
def cosbounds(j):
    # cos(j*pi/M) for j in [0,M/2], positive Taylor series terms
    # enclosed using successively rounded fixed point products.
    assert 0 <= 2*j <= M
    a=j*LO//M
    b=up(j*HI,M)
    low=high=term_low=term_high=S
    for i in range(1,10):
        den=S*S*(2*i)*(2*i-1)
        term_low=term_low*a*a//den
        term_high=up(term_high*b*b,den)
        if i%2:
            low-=term_high
            if i<9: high-=term_low
        else:
            low+=term_low
            high+=term_high
    assert low<=high
    return max(0,low),min(S,high)

@lru_cache(None)
def arc(a,b):
    # distance from nearest multiple of pi, piecewise linear
    assert a<=b
    def dist(j): return min(j%M,(-j)%M)
    i=min(dist(a),dist(b))
    j=max(dist(a),dist(b))
    if up(a,M)*M<=b: i=0
    if up(a-M//2,M)*M+M//2<=b: j=M//2
    return cosbounds(j)[0],cosbounds(i)[1]

@lru_cache(None)
def pref(c,d,i):
    z,Z=arc(i,i+1)
    l=c*z//S
    h=up(d*Z,S)
    a=S-up(h*h,S)
    b=S-l*l//S
    assert a>0
    A=isqrt(a*S)
    B=isqrt(b*S)+1
    return l,h,LO*(S+c)*S//(2*b*B),up(HI*(S+d)*S,2*a*A)

def rows(c,d,x,y):
    lows=[]; comps=[]
    for i in range(M):
        l,h,P,Q=pref(c,d,i)
        t,T=arc(i-y,i+1-x)
        L=max(0,P*max(0,t-h)//S-PAD)
        U=min(2*S,up(Q*max(0,T-l),S)+PAD)
        assert 0<=L<=U<=2*S
        lows.append(L)
        comps.append(2*S-U)
    def table(v):
        r=[sorted(v[i:i+N]) for i in range(0,M,N)]
        return r,[list(accumulate(row,initial=0)) for row in r]
    return table(lows),table(comps)

def adj(v):
    return [v[i-3]+v[i-4]+v[i-5] for i in range(8)]
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def tangent(low,mid2,err):
    vals,sums=low
    slope=adj(mid2)
    rem=S*(dot(slope,mid2)-err)
    for i in range(8):
        t=S*slope[i]
        a=bisect_right(vals[i],t//(3*N))
        rem+=4*(3*N*sums[i][a]-a*t)
    return rem>=0

def checkbox(c,d,x,y,counters):
    L,D=rows(c,d,x,y)
    def rec(l,h):
        counters['nodes']+=1
        for _ in range(20):
            al,ah=adj(l),adj(h)
            # All global minimum cuts must pass both tests, including ties.
            ll=[max(l[i],N-bisect_right(D[0][i],(6*N-2*al[i])*S//(3*N))) for i in range(8)]
            hh=[min(h[i],bisect_right(L[0][i],2*ah[i]*S//(3*N))) for i in range(8)]
            if any(a>b for a,b in zip(ll,hh)):
                counters['empty']+=1
                return True
            if ll==l and hh==h: break
            l,h=ll,hh
        if dot(h,adj(h))==0 or dot([N-u for u in l],adj([N-u for u in l]))==0:
            counters['isolated']+=1
            return True
        m=[a+b for a,b in zip(l,h)]
        r=[b-a for a,b in zip(l,h)]
        ar=adj(r)
        err=dot(r,ar)
        if tangent(L,m,err) or tangent(D,[2*N-u for u in m],err):
            counters['tangent']+=1
            return True
        can=[i for i in range(8) if r[i]>1]
        if not can: return False
        j=max(can,key=lambda i:r[i]*ar[i])
        left,right=h.copy(),l.copy()
        left[j]=right[j]=m[j]//2
        return rec(l,left) and rec(right,h)
    return rec([0]*8,[N]*8)

def run():
    stats=Counter()
    def cover(c,d,x,y):
        if checkbox(c,d,x,y,stats):
            stats['certified']+=1
            return
        if (y-x>1 and (y-x)*3*S>=(d-c)*M) or d-c<10000:
            assert y-x>1,(c,d,x,y)
            z=(x+y)//2
            cover(c,d,x,z)
            cover(c,d,z,y)
        else:
            z=(c+d)//2
            cover(c,z,x,y)
            cover(z,d,x,y)
    cover(0,C,0,M//2)
    print('VERIFIED. Eight sectors,',N,'subintervals per sector.')
    print('c in [0,13/50], theta in [0,pi/2], density allowance 1/100.')
    print(dict(sorted(stats.items())))
if __name__=='__main__': run()
