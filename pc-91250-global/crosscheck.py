"""Separate finite diagnostics using direct interlacing. No box exclusions."""
from math import exp, log, sqrt, fsum
from random import Random

def solve(A,f):
    n=len(f)
    for i in range(n):
        q=A[i][i]
        for j in range(i+1,n):
            v=A[j][i]/q
            A[j]=[a-v*b for a,b in zip(A[j],A[i])]
            f[j]-=v*f[i]
    for i in reversed(range(n)):
        f[i]=(f[i]-sum(A[i][j]*f[j] for j in range(i+1,n)))/A[i][i]
    return f
def sample(d):
    n=len(d)
    b=[(2*j-n+1)/n for j in range(n)]
    for rep in range(110):
        R=[[1/(x-y) if x!=y else 0. for y in b] for x in b]
        F=[sum(t*v for t,v in zip(row,d))-x for row,x in zip(R,b)]
        A=[[-t*t*v for t,v in zip(row,d)] for row in R]
        for i,row in enumerate(A):row[i]=1-sum(row)
        v=solve(A,F)
        s=1
        while min(b[i]-b[i-1]+s*(v[i]-v[i-1]) for i in range(1,n))<=0:s*=.5
        b=[x+s*y for x,y in zip(b,v)]
        if max(map(abs,v))<1e-13:break
    else:raise ArithmeticError
    def V(z):return z-sum(t/(z-y) for t,y in zip(d,b))
    c=[];w=[]
    for a,e in zip([-2]+b,b+[2]):
        for j in range(65):
            v=(a+e)/2
            if v==a or v==e:break
            if V(v)<0:a=v
            else:e=v
        z=(a+e)/2
        c.append(z)
        w.append(1/(1+sum(t/(z-y)**2 for t,y in zip(d,b))))
    assert abs(sum(w)-1)<1.e-8
    slacks=[];errs=[]
    for i,x in enumerate(b):
        L=fsum(u*log(abs(x-z)) for z,u in zip(c,w))
        slacks.append(exp(4*L)/d[i])
        a=0.
        for k in range(-20,19):
            r=4.**k
            p=-sqrt(r)*(1/V(complex(x,sqrt(r)))).imag
            a+=r/(1+r)-p
            assert p<=1/(1+d[i]/r+(1-d[i])/(1+d[i]/4+1.5*r))+1e-10
        errs.append(abs(2*a-2*L/log(2)))
    return min(slacks),max(errs)
rng=Random(2401)
for n in range(3,7):
    values=[]
    for j in range(30):
        p=[1. if j==0 else 2.**rng.uniform(-10,0) for _ in range(n)]
        values.append(sample([t/sum(p) for t in p]))
    z=min(x[0] for x in values)
    err=max(x[1] for x in values)
    assert z>=2/3 and err<.00005
    print("direct diagnostics n=%d min R^4/d=%.5f max log2 quadrature error=%.8f"%(n,z,err))

