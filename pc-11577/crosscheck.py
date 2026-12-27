"""A second enclosure by vertical sampling with a proven relative alias bound.
This uses the original Gaussian series at fixed heights and no renormalized coefficients.
"""
from fractions import Fraction as F
from math import factorial, isqrt
assert __debug__
D=10**32
H=10**46
N=2**146
W=10**86
K=5
L=32
def atan(q):
    terms=[F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(38)]
    return sum(terms),sum(terms[:-1])
p,q=atan(5)
r,s=atan(239)
low,high=16*p-4*s,16*q-4*r
assert low>3
def ceil(x): return -((-x.numerator)//x.denominator)
def bounds(x,y):
    # (1-y/N)^N <= exp(-y) <= exp(-x) <= (1+x/N)^(-N).
    assert 0<=x<=y<N
    lo=int(W*(1-y/N))
    hi=ceil(W/(1+x/N))
    for _ in range(146):
        lo=lo*lo//W
        hi=-((-hi*hi)//W)
    a=lo*D//W
    assert hi*D<=(a+2)*W
    return a
assert sum(F(8**j,factorial(j)) for j in range(22))>2001
assert sum(F(27,10)**j/factorial(j) for j in range(12))>14
assert F(4,14**30)<F(1,D)
def moments(h0,h1,limits):
    assert low*h0>F(27,10)
    acc={64:0,128:0}
    for r in range(L//2+1):
        g=[]
        for j in range(-K,K+1):
            t=(j+F(r,L))**2
            a=bounds(low*h0*t,high*h1*t)
            # Translate x by -1/4 so all coefficients are real.
            g.append(a if j%4 in (0,1) else -a)
        assert 5*(sum(map(abs,g))+23)<=6*D
        c=[D]
        for m in range(1,129):
            tmp=[0]*(len(c)+2*K)
            for j,a in enumerate(g):
                if a:
                    for k,b in enumerate(c):
                        tmp[j+k]+=a*b
            c=[v//D for v in tmp]
            if m in acc:
                acc[m]+=(1 if r in (0,L//2) else 2)*sum(v*v for v in c)
    result=[]
    alias=F(1,1000)
    for m,S in acc.items():
        A=F(S,L*D**2)
        err=m*F(6,5)**(m-1)*F(23+2*K*m+1,D)
        error=err*(2*F(6,5)**m+err)
        assert A>error and error<F(1,100000)
        result.append(((A-error)/(1+alias),(A+error)/(1-alias)))
    (a,b),(c,d)=result
    assert F(limits[0],1000)<a*a/d<=b*b/c<F(limits[1],1000)
    print('Vertical sampling confirms Q in',limits,'thousandths, including alias and rounding errors')
v=isqrt(3*H*H)//2
moments(F(v,H),F(v+1,H),(68,70))
moments(F(3,2),F(3,2),(102,103))
