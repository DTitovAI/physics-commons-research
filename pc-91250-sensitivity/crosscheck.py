"""Independent floating check, using Hermite interlacing and spectral residues."""
from math import log, fsum
def zero(f,l,r):
    for j in range(65):
        x=(l+r)/2
        if x in (l,r):break
        if f(x)>0:r=x
        else:l=x
    return x
def primary(n):
    d=1/n
    def hermite(x,k):
        p,q=1.,x
        for j in range(1,k):p,q=q,x*q-j*d*.5*p
        return q
    b=[]
    for k in range(1,n+1):
        ranges=zip([-2]+b,b+[2])
        b=[zero(lambda x: (-1)**(k-i-1)*hermite(x,k),l,r)
           for i,(l,r) in enumerate(ranges)]
    return b
def audit(n):
    d=1/n; b=primary(n); u=[(x*x-2+2*d)/3 for x in b]
    for i,x in enumerate(b):
        assert abs(x-fsum(d/(x-y) for y in b if x!=y))<1e-9
        assert abs(u[i]+fsum(d*((u[i]-v)/(x-y)-y)/(x-y)
                  for y,v in zip(b,u) if x!=y))<1e-9
    for z in [.17+.4j,-1+.13j,1.39+.006j]:
        V=z-sum(d/(z-y) for y in b)
        dz=(z*z-2+2*d)/3
        dv=dz+sum(d*((dz-v)/(z-y)-y)/(z-y) for y,v in zip(b,u))
        assert abs(dv-(z*V+2*d)/3)<1e-10
    def data(t):
        B=[x+t*v for x,v in zip(b,u)]
        D=[d*(1+t*x) for x in b]
        V=lambda z:z-fsum(m/(z-y) for y,m in zip(B,D))
        c=[zero(V,l,r) for l,r in zip([-2]+B,B+[2])]
        a=[1/(1+fsum(m/(x-y)**2 for m,y in zip(D,B))) for x in c]
        L=[fsum(w*log(abs(x-y)) for x,w in zip(c,a))+.5*log(2) for y in B]
        return c,a,L
    c,a,L=data(0)
    dot=[0.]*n
    for x,w in zip(c,a):
        v=w*fsum(d*(y+U/(x-y))/(x-y) for y,U in zip(b,u))
        dw=-w*w*fsum(d*(y-2*(v-U)/(x-y))/(x-y)**2 for y,U in zip(b,u))
        for j,y in enumerate(b):dot[j]+=dw*log(abs(x-y))+w*(v-u[j])/(x-y)
    t=1e-5
    Z=data(t)[2];Q=data(-t)[2]
    dif=max(abs((p-q)/(2*t)-v) for p,q,v in zip(Z,Q,dot))
    assert dif<2e-6 and L[-1]>L[-2]
    print('n',n,'n^(1/3) times last gap and tilt spread',*(round(x*n**(1/3),7)
           for x in (L[-1]-L[-2],max(dot)-min(dot))),'spectral FD error < 2e-6')
for n in (3,7,16,32,64):audit(n)
