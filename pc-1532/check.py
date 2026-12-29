"""Exact planar packing certificate for the distance-two chain argument."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

M, T = 12, 128
weights = (126,137,137,137,145,146,148,157,159,160,161,161)

def bounds(k):
    t=Q(k,T)
    assert 0 <= t <= 3
    low=sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(12))
    return low, low+t**24/factorial(24)

cos = [bounds(k) for k in range(385)]
def angular(c, upper):
    # cos is decreasing on [0,3]. Compare rational intervals only.
    assert -1 < c <= 1
    if c == 1:
        return 0
    lo,hi=0,384
    while hi-lo>1:
        k=(lo+hi)//2
        if cos[k][0]>c:
            lo=k
        else:
            hi=k
    assert cos[lo][0]>c>cos[hi][1]
    return hi if upper else lo

def matrices():
    bins=[(Q(i+M,M),Q(i+M+1,M)) for i in range(M)]
    gap,cap=[],[]
    for A in bins:
        gap.append(tuple(angular(max((r*r+s*s-1)/(2*r*s)
                                    for r in A for s in B), False) for B in bins))
        cap.append(tuple(angular((4-A[1]**2-B[1]**2)/(2*A[1]*B[1]),True)
                         for B in bins))
    return gap,cap

def maximum(ceiling,gap):
    def rec(a):
        out=0
        for j,h in enumerate(a):
            if h>ceiling[j]:
                continue
            nxt=tuple(min(b+1,max(x,h+g)) for b,x,g in zip(ceiling,a,gap[j]))
            assert nxt[j]>a[j]
            out=max(out, weights[j]+cached(nxt))
        return out
    cached=lru_cache(None)(rec)
    v=cached(tuple(-t for t in ceiling))
    cached.cache_clear()
    return v

if __name__=='__main__':
    gap,cap=matrices()
    print("weights", *weights)
    H=[maximum(row,gap) for row in cap]
    print("packing upper bounds",*H)
    print("strict slacks 25w-2H",*(25*w-2*v for w,v in zip(weights,H)))
    assert all(2*v < 25*w for w,v in zip(weights,H))
    assert 46*max(weights) < (Q(23,2)**2+1)*min(weights)
    print("planar ratio 23/2: strict contraction")
