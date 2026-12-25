"""Exact checks of the path estimate. No graph library required."""
from itertools import product
from random import Random
from functools import lru_cache
from collections import Counter

def scores(a,b,w):
    s=[0]
    for i,x in enumerate(b):
        s.append(s[-1]+a[i]-x)
    return s,[r+x-y for r,x,y in zip(s,a,w)]

def gap(h,p,i,t):
    return max(h[i:t])-max(h[p:i])

def tree(h,K,eps,stats):
    m=len(h)
    tested=far=0
    charges=[0]*m
    for j in range(1,K+1):
        c=4**(j-1)
        for p in range(0,m-4*c+1,4*c):
            t=p+4*c
            group=Counter()
            for i in range(p+c,p+3*c):
                delta=gap(h,p,i,t)
                tested+=1
                if abs(delta)>eps:
                    group[p if delta>0 else t-c]+=1
                    far+=1
            for first,n in group.items():
                assert n<=2*c and max(h[first:first+c])+eps<max(h[p:t])
                for k in range(first,first+c):
                    charges[k]+=1
    assert 6*tested>=3*K*m-4*4**K
    assert far<=2*sum(charges)
    assert all(x<=K and x*eps<=max(h)-y for x,y in zip(charges,h))
    stats['path arrays']+=1
    stats['middle cuts']+=tested
    stats['far cuts']+=far

def tree_test():
    stats=Counter()
    for m in range(1,10):
        for h in product((-2,0,1),repeat=m):
            tree(h,2,1,stats)
    r=Random(911)
    for m in (15,16,17,63,64,65,255,256,257,1024):
        for h in ([0]*m,list(range(m)),list(reversed(range(m))),
                  [r.randrange(-10,11) for _ in range(m)],[1000]+[0]*(m-1)):
            tree(h,5,2,stats)
    for m in (4,16,64):
        a=[r.randrange(-6,10) for _ in range(m)]
        b=[r.randrange(-6,10) for _ in range(m-1)]
        w=[r.randrange(-6,10) for _ in range(m)]
        s,h=scores(a,b,w)
        for i in range(m):
            for k in range(m):
                # Directly sum the actual old and new edges on each segment.
                v=17
                if i<=k:
                    diff=sum(a[i:k+1])-sum(b[i:k])-v-w[k]
                else:
                    diff=sum(b[k:i])-sum(a[k+1:i])-v-w[k]
                assert diff==h[k]-s[i]-v
                stats['two-sided exchanges']+=1
            aa=list(a)
            aa[i]+=31
            _,hh=scores(aa,b,w)
            assert hh==[x+31*(k>=i) for k,x in enumerate(h)]
            if i:
                assert gap(hh,0,i,m)-gap(h,0,i,m)==31
                stats['unit-slope cuts']+=1
    print('window and exchange checks',sorted(stats.items()))

if __name__=='__main__':
    tree_test()

from fractions import Fraction as F
from math import comb

def energy_test():
    # For independent Uniform(0,1), h(t)=t(1-t)/2.
    # The two optimizers change status at different thresholds l and r.
    # Their difference is a clamped ramp, up to sign and translation.
    # Direct first and second moments give the resampling variance.
    slopes=0
    strict=0
    for a in range(33):
        for b in range(a,33):
            l,r=F(a,32),F(b,32)
            width=r-l
            mean=width**2/2+(1-r)*width
            square=width**3/3+(1-r)*width**2
            bound=(r**2-l**2)/4-(r**3-l**3)/6
            assert 0<=square-mean**2<=bound
            assert bound<=width/8
            strict+=int(square-mean**2<bound)
            slopes+=1
    h=lambda x,t:min(x,t)
    at=lambda x:h(x,F(3,4))-h(x,F(1,4))
    assert at(1)-at(0)==F(1,2)
    assert all((x<F(1,4))==(x<F(3,4)) for x in (0,1))
    print('one-cost resampling',slopes,'threshold pairs, strict',strict,
          'endpoint-only test misses change',at(1)-at(0))

def constants():
    for K in range(1,101):
        tail=lambda j:F(12*j+4,9*4**j)
        assert tail(K)-tail(K+1)==F(K,4**K)
        assert sum(8*j+3 for j in range(K))<=4*K*K
    for D in (4,6,8,10,64):
        for m in range(1,41):
            z=8*D*D
            # Binomial union bound on the odd positions of a fixed path.
            assert D**(2*m)*sum(F(comb(m,k),z**(4*k))
                  for k in range((m+3)//4,m+1))<=F(1,4**m)
    for n in range(256,10001):
        L=int(n**0.5)
        q,r=divmod(n,L)
        assert L<=L+r<2*L and q*L+r==n and 2*q*L<=2*n
    # Third derivative of the cutoff has endpoints -60, maximum 30.
    for x,y in ((F(0),1),(F(1),0)):
        assert 1-10*x**3+15*x**4-6*x**5==y
        assert -30*x*x*(1-x)**2==0 and -60*x+180*x*x-120*x**3==0
        assert -60+360*x-360*x*x==-60
    assert -60+360*F(1,2)-360*F(1,2)**2==30
    print('tail and fourth-moment checks 100, rare-edge checks 200, partitions 9745, smooth cutoff OK')

if __name__=='__main__':
    energy_test()
    constants()
