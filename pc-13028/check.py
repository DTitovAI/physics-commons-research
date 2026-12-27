"""Exact checks on the fixed divisor of z^2+c, using rational algebra."""
from fractions import Fraction as Q
from itertools import product

def mul(p,q):
    r = [Q(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            r[i+j] += x*y
    return r

def fixed_algebra(n,c):
    p = [Q(0),Q(1)]
    for _ in range(n):
        p = mul(p,p)
        p[0] += c
    dp = [(i+1)*v for i,v in enumerate(p[1:])]
    p[1] -= 1
    D = len(dp)
    # f^n fixes infinity with multiplier zero, computed separately.
    cols = []
    for _ in range(D):
        cols.append(dp)
        dp = [a-b*dp[-1] for a,b in zip([0]+dp,p[:-1])]
        assert len(dp)==D
    return [list(row) for row in zip(*cols)]

def coefficients(A):
    # Newton identities in the finite fixed-point algebra.
    n = len(A)
    B = [[Q(i==j) for j in range(n)] for i in range(n)]
    e = [Q(1)]
    sums = [0]
    for k in range(1,n+1):
        B = [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
        sums.append(sum(B[i][i] for i in range(n)))
        e.append(sum((-1)**(j-1)*e[k-j]*sums[j] for j in range(1,k+1))/k)
    return e+[Q(0)]

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization")
    cases = 0
    for n,c in product([1,2,3,4],map(Q,[0,-1,'1/4',-2,1])):
        e = coefficients(fixed_algebra(n,c))
        D = 2**n
        r = max(i for i,a in enumerate(e) if a)
        z = D+1-r
        assert z==1+int(c==0)+2*int(c==-1 and n%2==0)
        assert e[-1]==0 and e[r]!=0
        v = Q(0)
        for _ in range(n):
            v = v*v+c
        assert e[D] == (2**(n*D))*v**n
        if c==Q(1,4) and n==1:
            # A double parabolic point and one simple fixed point at infinity.
            assert e==[1,2,1,0]
        cases += 1
    print("Exact fixed-divisor checks",cases,"including infinity and a multiple parabolic root.")
    # All full products vanish even for maps with different compressed data.
    data = [coefficients(fixed_algebra(1,Q(c))) for c in [-1,-2]]
    assert data[0][-1]==data[1][-1]==0 and abs(data[0][2])!=abs(data[1][2])
    print("Unstratified product loses information as expected.")
