"""Floating-point diagnostic for the profile and spacing formula. No proof uses convergence of this iteration."""
from math import exp,sqrt,floor
def evaluate(n,X=18.):
    h=X/n
    x=[(i+.5)*h for i in range(n)]
    v=[z*exp(-z) for z in x]
    def coefficients(v):
        total=h*sum(a*a for a in v)
        B=0.
        b=[]
        for a in v:
            inc=h*a*a/total
            b.append(B+.5*inc)
            B+=inc
        gamma=h*sum((r/((1+r)*y))**2 for r,y in zip(b,x))+.25/X
        # Remove the exactly integrated 1/x singularity.
        tail=-.75/X
        w=[0.]*n
        for i in reversed(range(n)):
            k=h*((1+b[i])**(-2)-1)/x[i]**2
            w[i]=1/x[i]+gamma+tail+.5*k
            tail+=k
        return w,b,gamma
    for it in range(160):
        w,b,gamma=coefficients(v)
        # Solve p''=p/w by midpoint propagation backwards. At X use the decaying slope.
        p=sqrt(gamma+.25/X)
        u=1.
        out=[0.]*n
        for i in reversed(range(n)):
            mid=(p+h*u/2)/(1-h*h/(4*w[i]))
            out[i]=mid/w[i]
            p=2*mid-p
            u+=h*out[i]
        out=[z/u for z in out]
        delta=max(abs(a-bb) for a,bb in zip(out,v))
        v=out
        if delta<1.e-12:break
    assert delta<1.e-10
    w,b,gamma=coefficients(v)
    c=[(vv/(y*(1+r)))**2 for y,r,vv in zip(x,b,v)]
    def dual(a):
        integers=[max(1,floor(.5+sqrt(.25+a/y))) for y in c]
        return h*sum(1/k for k in integers),h*sum(y*(k-1)+a/k for y,k in zip(c,integers))-a
    lo,hi=0.,1024.
    for _ in range(55):
        mid=.5*(lo+hi)
        if dual(mid)[0]>1:lo=mid
        else:hi=mid
    K=dual(mid)[1]
    return p/u,mid,K,2*sqrt(2)*K, -.5+.25*h*sum(c)

if __name__=='__main__':
    print('Diagnostics only, no certified digits. Columns: mesh count, I, a, K, limit, common correction')
    for n in (900,1800,3600,7200,14400):
        print(n,*(format(v,'.8f') for v in evaluate(n)))
