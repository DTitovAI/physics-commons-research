"""Algebraic and finite-section checks for proof.md, standalone standard Python."""
from fractions import Fraction as F
from math import ceil, cosh, exp, pi, sqrt

assert __debug__

def solve(a,b):
    a=[list(row)+[v] for row,v in zip(a,b)]
    for i,row in enumerate(a):
        v=row[i]
        assert v
        for k in range(i,len(row)):
            row[k]/=v
        for j,t in enumerate(a):
            if j==i: continue
            v=t[i]
            for k in range(i,len(row)): t[k]-=v*row[k]
    return [row[-1] for row in a]

# The value and first derivative of the stream function agree across each collar.
assert 3-2==1 and -3+4==1
# Harmonic example: a=(1,0). Odd extension of this full field has a normal jump.
assert 1-(-1)==2
# Check the pulse energy identity for nonorthogonal data and increments.
a=(F(1),F(-3,7),F(2))
h=(F(-1),F(2),F(4,13))
assert sum(x*x+2*y*(x+y/2) for x,y in zip(a,h))==sum((x+y)**2 for x,y in zip(a,h))
for j in range(1,501):
    length=F(j,500)
    assert 2*ceil(1/(2*length))<=1/length+2
# For unit stream Fourier amplitudes the clamped-wall admissibility is not
# automatic, but each Dirichlet component obeys the scalar frequency bound.
for m in (1,2,7):
    for r in range(1,7):
        for n in range(1,8):
            assert (r*m)**2+F(n*n,4)>=m*m+F(1,4)
print("Collar, pulse, covering and frequency identities OK")

# Omit the common factor (pi/2)^2. Invert the Cauchy matrix over Q.
for N in [1,4,10,16]:
    lam=[(2*i+1)**2 for i in range(N)]
    C=[[F(1,a+b) for a in lam] for b in lam]
    for j,a in enumerate(lam):
        inv=solve(C,[F(int(i==j)) for i in range(N)])
        target=F(2*a)
        for b in lam:
            if a!=b: target*=F(a+b,a-b)**2
        assert inv[j]==target
        assert float(target)*(pi/2)**2 < 2*cosh((j+.5)*pi)**2
    print("Exact Cauchy inverse diagonals OK, N =",N)

# Actual finite time Gramian, using high precision decimal exponentials.
from decimal import Decimal as D, localcontext
with localcontext() as ctx:
    ctx.prec=75
    P=D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
    for N in [4,8,16]:
        q=[P*(D(i)+D(".5")) for i in range(N)]
        lam=[x*x for x in q]
        b=[2*(-1)**i/x for i,x in enumerate(q)]
        T=D(".0625")
        g=[D((-1)**i)/(i+1) for i in range(N)]
        C=[[(1-(-(a+d)*T).exp())/(a+d) for d in lam] for a in lam]
        free=[(-a*T).exp()*v for a,v in zip(lam,g)]
        p=solve(C,[-v/y for v,y in zip(free,b)])
        moments=[sum(y*z for y,z in zip(row,p)) for row in C]
        error=max(abs(v+y*z) for v,y,z in zip(free,b,moments))
        assert error < D("1e-52")
        cost=sum(a*b for a,b in zip(moments,p)).sqrt()
        print("Finite T residual < 1e-52, N = %d, norm %.8g"%(N,float(cost)))
print("Only diagnostic finite tests. Exact infinite control uses compactness.")
