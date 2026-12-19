"""Finite part. All comparisons use rational or enclosing ball arithmetic."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from flint import arb as R,arb_series as S,ctx
@lru_cache(None)
def exact(mask,n):
    # First still-available vertex in a uniform order. Distribution by occupied count.
    if not mask:return (Q(1),)
    out=[Q(0)]*(n+1)
    active=[i for i in range(2*n) if mask>>i&1]
    for i in active:
        closed=(1<<i)|(1<<(i^1))
        if i>=2:closed|=1<<(i-2)
        if i+2<2*n:closed|=1<<(i+2)
        for j,p in enumerate(exact(mask&~closed,n)):
            if p:out[j+1]+=p/len(active)
    return tuple(out)
def check_finite(size=2048):
    ctx.cap=size+5
    ctx.prec=128
    n=5
    out=exact((1<<(2*n))-1,n)
    a,b,c=[out[n-h]/d for h,d in enumerate((2,6,2))]
    assert [a,b,c]==[Q(1483,6300),Q(373,4725),Q(1,36)]
    assert a*c/b**2==Q(2335725,2226064) and (a*c/b**2)**5<Q(13,10)
    print('Exact n=5 per-pattern averages',a,b,c)
    f=[R(1)]
    for i in range(1,ctx.cap):f.append(f[-1]/i)
    Z=S([0,1])
    # D=(1-z)e^z. Compute 1-D explicitly with positive coefficients.
    one_minus_D=S([0]+[(j-1)*f[j] for j in range(1,ctx.cap)])
    inv=1/(2-one_minus_D)
    Srun=S([one_minus_D[j+2] for j in range(size+2)])*inv
    half=[v/2**i for i,v in enumerate(f)]
    T=2*S(half)*inv
    J=S([-(((-1)**i+1-2*i)*v)/(2*(2*i-1)) for i,v in enumerate(half)])
    Y=T*J
    C=(Y*Y/2).integral()
    TY=T*Y
    E=S([TY[i]/(2*i+3) for i in range(size)])
    runs=E*E
    prev=[C[i] for i in range(size+1)]
    assert all(x>0 for x in prev[1:])
    def row(h,ps):
        return [R(0)]*(2*h+1)+[ps[j] for j in range(size-2*h)]
    cur=row(1,runs)
    cnt=0
    for h in range(1,(size-1)//2):
        runs*=Srun
        nxt=row(h+1,runs)
        for n in range(2*h+3,size+1):
            t=n-2*h-1
            N=t+h
            dl=h*(N+1)*t*(t-1)
            dr=(h+1)*N*(t+1)*(t+2)
            assert cur[n]>0 and nxt[n]>0
            if n==5:continue
            assert 10*n*dr*prev[n]*nxt[n]>(10*n+3)*dl*cur[n]**2,(n,h)
            cnt+=1
        prev,cur=cur,nxt
    assert cnt+1==sum((n-1)//2-1 for n in range(5,size+1))
    print('Through length',size,'triples including equality',cnt+1,'strict tests',cnt)
if __name__=='__main__':check_finite()
