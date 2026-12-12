"""Cross-check the cut certificates with direct Arb logarithms and a different scale.
This cross-check is separate from the verifier in bounds.py. It covers the cuts only.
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
    print('m',m,'L',l,'number of cuts',len(points),'worst signed excess excluding strict-prefix test in 1/100000',worst)

if __name__=='__main__':
    assert __debug__
    h=A(44)/10
    cuts3=[249,607,903,1053,1141,1197,1235,1263,1284,1300,1313,1324,1333,
           1341,1348,1355,1361,1367,1372,1377,1382,1387,1392,1397,1402,1407,
           1412,1418,1424,1431,1439,1448,1459,1473,1492,1520,1568,1760]
    check(3,1760,1760,h,1760,660,cuts3,[66]+[98]*37,False,distances(h/1760,1760,1760))
    h=A(28)/10
    cuts=[49,81,176,227,255,272,283,291,297,302,306,309,312,315,318,321,324,327,330,334,339,346,357,394,400]
    check(4,400,400,h,400,150,cuts,[40]*2+[86]*23,False,distances(h/400,400,400))
    h=A(29)/10
    grid=distances(h/200,200,200)
    for m in range(5,12):
        check(m,200,200,h,200,75,[17,45,94,122,138,150,160,171,198,200],[40]*2+[86]*8,False,grid)
    grid=distances(A(1)/160,360,448)
    for i,cs in enumerate([[360],[328,360],[297,334,360],[282,311,360],
                            [272,300,321,360],[263,294,309,324,360]],23):
        check(4,360,16*i,A(i)/10,16*(i-1),160,cs,[0]+[50]*(len(cs)-1),
              True,[g[:16*i] for g in grid])
