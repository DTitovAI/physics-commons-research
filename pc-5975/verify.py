"""PC-5975. Exact finite-grid lower bounds, small Fourier and node checks."""
from fractions import Fraction as F
from math import factorial, isqrt, sqrt, pi, sin, erf, prod, comb
from itertools import product
from random import Random

def atan(x,n):
    return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
lo=16*atan(F(1,5),16)-4*atan(F(1,239),5)
hi=16*atan(F(1,5),17)-4*atan(F(1,239),6)
assert F(25,8)<lo<hi<F(22,7)
# Enclose pi by coarser rational endpoints for fast Taylor evaluation.
D=10**14
pl=F(int(D*lo),D)
ph=F(int(D*hi)+1,D)
def vs(q):
    x,y=q*pl/2,q*ph/2
    assert y<pl/2
    def series(z,n):
        return sum((-1)**j*z**(2*j+1)/factorial(2*j+1) for j in range(n))
    return F(int(D*series(x,10)),D),F(int(D*series(y,11))+1,D)
def lower_root(x):
    assert x>0
    a=isqrt(int(x*D**2))
    assert F(a*a,D**2)<=x<F((a+1)**2,D**2)
    return F(a,D)
def grid(k,T):
    q=[F(i+1,T+2) for i in range(T+1)]
    V=[vs(qi) for qi in q]
    a=[F(0)]+[x**(k-1) for x in q]
    return k*lower_root(2/ph)*sum(lower_root((V[i+1][0]-V[i][1])*(a[i+1]-a[i])) for i in range(T))
assert 128**2*3*100>21**2*105**2
for k,T in [(4,64),(6,32),(8,32),(10,32),(20,64)]:
    b=grid(k,T)
    assert b>F(21,10)
    print("certified F for k=%d T=%d > %d.%06d"%(k,T,int(b),int(b*10**6)%10**6))

def walsh(m,ell):
    # Allow garbage hidden in the output index. Build a normalized family of
    # amplitudes by a full Walsh transform of an error-supported input.
    N=1<<m
    coeff=[1+((13*s)%11) if s.bit_count()<=ell else 0 for s in range(N)]
    den=sum(c*c for c in coeff)
    mu=F(sum(c*c*s.bit_count() for s,c in enumerate(coeff)),den)
    score=0
    for j in range(N):
        ps=[sum(c*(-1)**((j^z)&s).bit_count() for s,c in enumerate(coeff))**2 for z in range(N)]
        assert sum(ps)==den*N
        score+=sum((m-2*(j^z).bit_count())*p for z,p in enumerate(ps))
    corr=F(score,N*N*den*m)
    edge=F(2*sum(c*coeff[s^(1<<i)] for s,c in enumerate(coeff) for i in range(m) if s>>i&1),den*m)
    assert corr==edge and (m*corr)**2<=4*mu*(m-mu)
for m in range(2,7):
    for r in range(m+1):walsh(m,r)
print("Walsh identity and mean inequality PASS")

def amp(edges,J,d,k,seeds,T):
    n=len(seeds)
    q=[(i+1)/(T+2) for i in range(T+1)]
    v=[sin(pi*t/2) for t in q]
    c=[sqrt((v[t+1]-v[t])/(q[t]**(k-1)-(q[t-1]**(k-1) if t else 0))) for t in range(T)]
    K=[]; Y=[]
    for t in range(T+1):
        w=[c[l]-(c[l+1] if l<t-1 else 0) for l in range(t)]
        X=[sqrt(v[0])*seeds[i]+sum(w[l]*K[l][i] for l in range(t)) for i in range(n)]
        y=[erf(u/sqrt(2*(1-v[t]))) for u in X]
        Y.append(y)
        if t==T: return y
        g=[0.0]*n
        for a,s in zip(edges,J):
            for i in a: g[i]+=s*prod(y[j] for j in a if j!=i)/sqrt(d)
        K.append([g[i]-(k-1)*sqrt(2/pi)*sum(w[l]*q[l]**(k-2)*Y[l][i] for l in range(t)) for i in range(n)])
rng=Random(12)
k,d,m=4,12,120
n=k*m//d
parts=[]
for j in range(k):
    col=[j*(m//d)+i//d for i in range(m)]
    rng.shuffle(col);parts.append(col)
edges=list(zip(*parts))
J=[rng.choice([-1,1]) for a in edges]
z=[rng.gauss(0,1) for i in range(n)]
g=[rng.choice([-1,1]) for i in range(n)]
u=amp(edges,J,d,k,z,6)
v=amp(edges,[s*prod(g[i] for i in a) for s,a in zip(J,edges)],d,k,[a*b for a,b in zip(g,z)],6)
assert max(abs(u[i]-v[i]*g[i]) for i in range(n))<1e-10
print("Node AMP gauge covariance PASS. Finite checks do not establish the limiting comparison.")
