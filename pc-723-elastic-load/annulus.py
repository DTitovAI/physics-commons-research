"""Check (15) on the full specified annulus with rational arithmetic.
Python 3.9+, standard library. Polynomial degree at most four.
"""
from fractions import Fraction as F
if not __debug__:raise RuntimeError("Assertions required")

# x=r/R0. Use exact polynomial arithmetic in y=x-1.
def add(*args):
    return tuple(sum(c[m] if m<len(c) else 0 for c in args)
                 for m in range(max(map(len,args))))
def scale(a,c):return tuple(a*h for h in c)
def mul(c,d):
    p=[F(0)]*(len(c)+len(d)-1)
    for i,v in enumerate(c):
        for j,w in enumerate(d):p[i+j]+=v*w
    return tuple(p)
def deriv(c):return tuple(c[i]*i for i in range(1,len(c)))
def sq(c):return mul(c,c)
def eq(c,d):return not any(add(c,scale(-1,d)))
x=(F(1),F(1))
u=(F(1),F(0),F(-3,2))
def rad(c):return mul(x,deriv(c))

for n in range(1,13):
    b=scale(F(-1,n),add(u,rad(u)))
    assert eq(add(u,scale(n,b)),scale(-1,rad(u)))
    L=add(sq(u),sq(b),scale(2*n,mul(u,b)))
    angular=add(scale(-1,sq(rad(u))),mul(add(scale(n,u),b),rad(b)))
    assert eq(scale(2,angular),rad(L))
    unsquared=add(sq(rad(u)),sq(rad(b)),scale(-1,rad(L)),L)
    bracket=add(scale(3,sq(rad(u))),
                sq(add(rad(b),scale(-1,b),scale(-n,u))),
                scale(1-n*n,sq(u)))
    assert eq(unsquared,bracket)
    if n==2:
        assert (u[0],rad(u)[0],b[0],rad(b)[0])==(1,0,F(-1,2),F(3,2))
        assert bracket[0]==-3
        error=sum(abs(c)*F(1,100)**j for j,c in enumerate(bracket) if j)
        assert bracket[0]+error < -2
        print('Radial bracket for n=2 in powers of r/R0-1:',*[str(x) for x in bracket])
        print('Certified upper bound throughout the annulus:',bracket[0]+error)
print('Divergence, integrated determinant and pressure-square identities passed for n=1,...,12')
# The two linear changes of variable used in (13) and (18).
for K in (1,3,13,179):
    for j in range(1,101):
        d=F(j,100) # d=exp(-t)
        s=K*(1-d)
        k=K-s
        assert K*d**2/k==1-s/K
        a=F(5,7)
        assert (-2-k*a+1)/k==-1/k-a
print('Load-time substitution and rescaled growth identities passed in 400 rational tests')
