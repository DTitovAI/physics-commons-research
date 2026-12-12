"""Check speed.py height cuts again with direct Arb logarithms, scale 10^5.
Adapted from Denis Titov's PC-966 #660 replay.py in commit
013cd2ecee6fd8f598905548bfe294d9a2f7da37. Only cut data are imported.
"""
from flint import arb as A, ctx
import numpy as np
ctx.prec=128
R=100000
def dn(x):
    return int((x*R).lower().floor().unique_fmpz())
def up(x):
    return -dn(-x)

def distances(ds,n,l):
    s=[(-ds*i).exp() for i in range(l+1)]
    c=[2*(1-(i*A.pi()/n).cos()) for i in range(n+1)]
    lower=np.zeros((l,n),dtype=np.int64)
    upper=lower.copy()
    rim=lower.copy()
    for j,(top,bot) in enumerate(zip(s,s[1:])):
        a=(1-top)**2
        b=(1-bot)**2
        h=(1-top*top)/2
        for i in range(n):
            if j or i:
                lower[j,i]=dn((a+bot*c[i]).log()/2)
            den=b+top*c[i+1]
            upper[j,i]=up(den.log()/2)
            rim[j,n-1-i]=min(12*R,dn(A(1)/2+h/den))
    return lower,upper,rim

def check(m,n,l,box,b,t,points,vs,margin,grid):
    ll,lh,k=grid
    ds=box/l
    a=A(2)/m
    d=a/(1-(-ds*b*a).exp())
    il=np.array([dn(ds*min(j,t)) for j in range(l)])[:,None]
    iu=np.array([up(ds*min(j+1,b)) for j in range(l)])[:,None]
    wl=np.array([dn((-ds*(j+1)*a).exp()) for j in range(l)])[:,None]
    wh=np.array([up((-ds*j*a).exp()) for j in range(l)])[:,None]
    # Reconstruct reflected and translated distances with explicit index lists.
    tail=ll[[j-b if j>=b else b-j-1 for j in range(l)]]
    grid2=lh[[j-t if j>=t else t-j-1 for j in range(l)]]
    def mul(x,y):
        return -((-np.where(y>=0,up(x),dn(x))*y)//R)
    def reflect(j):
        y=j%(2*n)
        return y if y<n else 2*n-1-y
    p=0
    worst=-10**9
    for q,v in zip(points,vs):
        assert q>p
        e=a*v/(100*(1-(-ds*t*a).exp()))
        assert 0<d<1 and 0<=e<2
        u=0 if margin else 100-v
        base=mul(d,iu-tail)-il*dn(e)//R
        base+=mul(d-e,(lh if d>e else ll)[:,::-1])
        base-=u*k//100
        shifted=grid2[:,[reflect(i+q) for i in range(n)]]+grid2[:,[reflect(i-q) for i in range(n)]]
        base+=mul(e/2,shifted)
        weighted=-((-np.where(base>0,wh,wl)*base)//R)
        weighted[b-1:b+1,0]=32*wh[b-1:b+1,0]
        if e>d:
            weighted[0,-1]=32*wh[0,0]
        paths=np.vstack((np.zeros(n,dtype=np.int64),weighted.cumsum(axis=0)))
        if not p and not margin:
            z=max(paths[1:,:q].max(),paths[1:t+1,q:].max())
            assert z<0,(m,'prefix',z)
        else:
            r=np.maximum.reduce(paths,axis=0)
            r[:p]=paths[t:,:p].max(axis=0)
            r[q:]=paths[:t+1,q:].max(axis=0)
            ub=ds*int(r.sum())/(n*R)
            limit=A(100-v)/100 if margin else A(0)
            assert ub<limit,(m,p,q,ub,limit)
            worst=max(worst,up(ub-limit))
        p=q
    assert p==n
    return worst


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    from ast import parse, literal_eval, Assign, Name
    from pathlib import Path
    data = parse(Path(__file__).with_name("speed.py").read_text())
    cuts, = [literal_eval(v.value) for v in data.body
             if isinstance(v,Assign) and isinstance(v.targets[0],Name)
             and v.targets[0].id=="CUTS"]
    n = 1760
    grid = distances(A(1)/400,n,n)
    b = 1040
    excess = []
    for l,t,v,points in cuts:
        assert b<l<=n and 0<t<=b and 0<v<100
        result = check(3,n,l,A(l)/400,b,t,points,[v]*len(points),True,
                       [array[:l] for array in grid])
        excess.append(result)
        b = l
    assert b==1760
    print("Direct-log replay:",len(cuts),"intervals,",sum(len(c[-1]) for c in cuts),
          "cuts, worst excess (units 1/100000)",max(excess))
