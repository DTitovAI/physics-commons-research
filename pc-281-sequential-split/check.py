"""Rational proof of the split inequalities, no optimizer, standard library."""
from fractions import Fraction as Q
from math import isqrt
if not __debug__:
    raise SystemExit("Assertions required")

def check(l,r):
    # All quantities bounded on [l,r]. m only needs an upper bound.
    m=Q(isqrt(((1-l*l)*10**24).__floor__())+1,10**12)
    assert m*m>=1-l*l
    # Globally decreasing B, L, positive N. K grows with s.
    N=1+4*l*l
    B=Q(1,2)-r/3
    K=Q(73,300)*r
    if N*B < (3+2*m)*K:
        return False
    if N*B>=5*K:
        return True
    if l<Q(3,5):
        return False
    p=5*K/(N*B)-1
    if p>=1:
        return False
    # T = B/L = (1-2s/3)/(1-s/2) decreases
    T0=B/(Q(1,2)-r/4)
    T1=(Q(1,2)-l/3)/(Q(1,2)-l/4)
    if T1*p>=1:
        return False
    F0=(1-r/2)/T1
    F1=(1-l/2)/T0
    G0=2/(3*T1)
    G1=2/(T0*(3-(p*T1)**2))
    return F0>=m*G1 and F1+r*T1*p*p+m*max(abs(1-G0),abs(1-G1))<=1

def cover(l,r,depth):
    if check(l,r):
        return 1,depth
    assert depth<25,(l,r)
    a,b=cover(l,(l+r)/2,depth+1)
    c,d=cover((l+r)/2,r,depth+1)
    return a+c,max(b,d)

if __name__=='__main__':
    print('closed intervals and maximum depth',*cover(Q(0),Q(1),0))
    w=Q(91,200)
    tau=(w-Q(1,3))/w
    assert tau==Q(73,273)
    for n in range(1,7):
        v=1/(3-tau**(n-1))
        A=3-6*v
        for i in range(n-1):
            H=(w*A-v)/(w-Q(1,3))
            assert 0<=H<A<=1 and H/3+(A-H)*w==v
            A=H
        assert A==0 and v>Q(1,3)
        print(n,v,'lower bound in units of 10^-10',int(v*10**10))
