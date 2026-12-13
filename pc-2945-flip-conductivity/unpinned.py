"""Polynomial unpinned trial. Compute directional derivatives directly with rationals."""
from fractions import Fraction as F
from itertools import product

def derivatives(r,p,a,b,g):
    n=len(r)
    force=[a*x+b*x**3+g*x**5 for x in r]
    K=[a+3*b*x*x+5*g*x**4 for x in r]
    D=[6*b*x+20*g*x**3 for x in r]
    DD=[6*b+60*g*x*x for x in r]
    dr=[p[(i+1)%n]-p[i] for i in range(n)]
    dF=[k*v for k,v in zip(K,dr)]
    dp=[force[i]-force[i-1] for i in range(n)]
    ddp=[dF[i]-dF[i-1] for i in range(n)]
    J=H=AJ=AH=diag=0
    for i in range(n):
        j=(i+1)%n
        J-=(p[i]+p[j])*force[i]/2
        AJ-=((dp[i]+dp[j])*force[i]+(p[i]+p[j])*dF[i])/2
        diag+=K[i]*(p[i]**2-p[j]**2)/2
        z=a/K[i]-1
        dz=-a*D[i]/K[i]**2
        ddz=-a*DD[i]/K[i]**2+2*a*D[i]**2/K[i]**3
        s=p[i]*dp[j]-p[j]*dp[i]
        ds=p[i]*ddp[j]-p[j]*ddp[i]
        t=p[i]*p[j]*(p[i]+p[j])
        dt=(dp[i]*p[j]+p[i]*dp[j])*(p[i]+p[j])+p[i]*p[j]*(dp[i]+dp[j])
        H+=s*z+t*dz
        AH+=ds*z+(s*dz+t*ddz)*dr[i]+dt*dz
    assert AJ==diag
    if b==g==0: assert H==AH==AJ==0
    return J+H/2,AJ+AH/2

for n in (5,7):
    p=[F(i+2,4) for i in range(n)]
    r=[F((i*i+1)%7-2,3) for i in range(n)]
    assert sum(r)!=0
    for b,g in [(0,0),(F(3,5),0),(F(-1,5),F(2,3))]:
        arr=[derivatives(r,[x*s for x,s in zip(p,v)],F(5,4),b,g)
             for v in product((1,-1),repeat=n)]
        for bit in range(n):
            for i in range(1<<n):
                if i & (1<<bit): continue
                j=i+(1<<bit)
                x,y=arr[i],arr[j]
                arr[i]=tuple(a+b for a,b in zip(x,y))
                arr[j]=tuple(a-b for a,b in zip(x,y))
        for i,(x,y) in enumerate(arr):
            k=bin(i).count('1')
            assert k==1 or x==0
            assert k==2 or y==0
        print('sites',n,'cubic and quintic force',b,g,'all sign sectors exact')
