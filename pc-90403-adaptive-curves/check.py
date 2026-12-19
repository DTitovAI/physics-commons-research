"""Integer diagnostics for the weighted blocks and incidence examples."""
from itertools import permutations
from math import prod
def require(flag):
    if not flag:
        raise ArithmeticError("diagnostic failed")
def margins(Q,K):
    lam=lambda i:4+620*(i-1)
    ratio=2**24
    while ratio<=100*(K+1000):
        ratio*=2
    upper=K-612-lam(Q)
    lower=lam(2)-lam(1)-612
    cross=(lam(2)-1)*ratio-K-602-lam(Q)
    require(min(upper,lower,cross)>0)
    require(ratio>8*(2*K+10))
    for q in range(1,Q+1):
        # Both slope and intercept in the summability exponent are negative.
        require(4*q<8*Q+10 and 6*q-2<8*Q+10)
    print("Q, K, ratio, least upper slack, same-stage lower slack",Q,K,ratio,upper,lower)
margins(8,5000)
require(5000-612-(4+620*8)<0)
for Q in [2,3,4,6,8,9,24,100,10000]:
    margins(Q,5000+1000*Q)
def det(rows):
    n=len(rows)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               *prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))
def evaluate(points,func):
    return det([func(x,y) for x,y in points])
line=lambda x,y:[1,x,y]
circle=lambda x,y:[1,x,y,x*x+y*y]
conic=lambda x,y:[1,x,y,x*x,x*y,y*y]
# Units of 1/16, all examples in the observation annulus.
for basis,pts,off in [
 (line,[(8,0),(9,0),(10,0)],(10,1)),
 (circle,[(10,0),(-10,0),(0,10),(0,-10)],(0,-9)),
 (conic,[(10,0),(-10,0),(0,10),(0,-10),(6,8),(-6,8)],(-6,7))]:
    require(all(64<=x*x+y*y<=144 for x,y in pts+[off]))
    a=evaluate(pts,basis)
    b=evaluate(pts[:-1]+[off],basis)
    require(a==0 and b!=0)
    print("basis dimension and determinants on/off curve",len(pts),a,b)
print("These checks do not simulate the Euler evolution.")
