from fractions import Fraction as F
def qtest(g,b,t):
    a,d=g+b,g-b
    # rational rotation of eigenvectors
    c=(1-t*t)/(1+t*t);s=2*t/(1+t*t);zq=c*c-s*s;xq=2*c*s
    O=a*xq/(2*zq)
    m=a*a+2*O**2
    z=d*a/m;x=2*O*d/m
    assert x*zq==z*xq and zq*zq+xq*xq==1
    if (g,b,t)==(6,1,F(1,3)):
        assert (c,s,O)==(F(4,5),F(3,5),12)
        # Multiply the original stationary density by the two eigenvectors
        for v,w,num in [(4,3,231),(-3,4,106)]:
            assert ((1+z)*v+x*w,x*v+(1-z)*w)==(F(2*num*v,337),F(2*num*w,337))
    mu=d*O**2/m
    ux=a*O/m;uz=-a*a/(2*m)
    u0=-ux*x-uz*z
    p=[(1+z/zq)/2,(1-z/zq)/2]
    a0=[c,-s];a1=[s,c]
    L=[[v*w for w in a1]for v in a0]
    off=ux*zq-uz*xq;h=ux*xq+uz*zq
    act=g*(1-z)/2+b*(1+z)/2
    v=act+g*(1-z)*(u0+uz)-b*(1+z)*(u0-uz)
    cost=cor=check=F()
    for ell,r,eps in [(L,g,1),(list(zip(*L)),b,-1)]:
        for i in range(2):
            for j in range(2):
                f=p[i]*r;rev=p[j]*(a-r)
                w=(f-rev)/(f+rev)
                k=ell[j][i]
                bracket=off*(ell[1-j][i]-ell[j][1-i])
                cost+=f*k*k*w*w
                cor+=f*w*k*bracket
                check+=f*((eps+2*(i-j)*h)*k+bracket)**2
    assert check==v
    bound=(mu+cor)**2/cost
    assert bound<=v
    return (O,mu,v,cost,cor,bound,mu**2/cost,act)
from itertools import product
from math import exp, tanh
def mul(A,B):
    a,b,c,d=A;e,f,g,h=B
    return (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h)
def tr(A):return (A[0],A[2],A[1],A[3])
def scale(s,A):return tuple(s*v for v in A)
def add(*M):return tuple(map(sum,zip(*M)))
def inner(A,B):return F(1,2)*sum(x*y for x,y in zip(A,B))
def off(A):return (0,A[1],A[2],0)
I=(1,0,0,1)
def window(N):
    ks=[scale(F(1,15),(3*a,-4*b,4*a,3*b)) for a,b in [(1,2),(2,1),(2,2)]]
    c=(-1,0,1)
    assert add(*(mul(tr(k),k)for k in ks))==add(*(mul(k,tr(k))for k in ks))==I
    # break symmetry of the current by a second, unital, biased channel
    ks=[scale(F(3,5),k) for k in ks]+[scale(F(4,5),I)]
    c=(-1,0,1,1)
    # The last mark needs a zero partner. Avoid zero-over-zero in symmetric pairs.
    ks.append((0,0,0,0));c+=(-1,)
    rev=(2,1,0,4,3)
    def ratio(v,w):return (v*v-w*w)/(v*v+w*w) if v or w else 0
    w=[tuple(x*ratio(x,y)for x,y in zip(k,tr(ks[rev[r]])))for r,k in enumerate(ks)]
    p=sum(inner(a,a)for a in w)
    G=add(*(mul(tr(a),b)for a,b in zip(ks,w)))
    B=(G[0]-p,0,0,G[3]-p)
    j=add(*(scale(v,mul(tr(k),k))for k,v in zip(ks,c)))
    mu=inner(I,j)
    assert inner(G,I)==p and inner(I,B)==0
    mass=mean=second=F()
    for path in product(range(4),repeat=N):
        k=I
        for r in path:k=mul(ks[r],k)
        x=sum(c[r]for r in path)
        q=inner(k,k)
        mass+=q;mean+=x*q;second+=x*x*q
    assert mass==1 and mean==N*mu
    V=second-mean**2
    u=(0,0,0,0);total=C=proj=F()
    for _ in range(N):
        prev=add(j,scale(-mu,I),*(mul(tr(k),mul(u,k))for k in ks))
        orth=(0,0,0,0)
        for k,h,v in zip(ks,w,c):
            d=add(scale(v-mu,k),mul(u,k),scale(-1,mul(k,prev)))
            total+=inner(d,d);proj+=inner(h,d)
            orth=add(orth,mul(tr(k),d))
            C+=inner(h,add(mul(off(u),k),scale(-1,mul(k,off(prev)))))
        assert not any(orth)
        u=prev
    assert total+inner(u,u)==V
    assert proj+inner(B,u)==N*mu*(1-p)+C
    cost=N*(p-inner(G,G))
    b3=inner(u,u)+proj**2/cost
    b4=(N*mu*(1-p)+C)**2/(cost+inner(B,B))
    assert 0<b4<=b3<=V and cost+inner(B,B)<=N*p*(1-p)
    if N>=2:assert C
    print('N',N,'variance, (3), (4), correction',*[round(float(x),8)for x in (V,b3,b4,C)])

def heat():
    # Conditional sign laws, a thermal incoming pair with x=1/2, z=1/4, gap 1
    eta=F(1,3);a=[F(2,5),F(1,5)]
    N=5
    first=second=F()
    for x in a:
        d={1:x*(1+eta)/2,-1:x*(1-eta)/2,0:1-x}
        for path in product(d,repeat=N):
            p=F(1,2)
            for r in path:p*=d[r]
            first+=p*sum(path);second+=p*sum(path)**2
    E=lambda v:sum(v)/2
    m=E(a);m2=E([x*x for x in a])
    V=second-first**2
    initial=N*N*eta**2*(m2-m*m)
    assert V==initial+N*(m-eta**2*m2)
    p=eta**2*m;gg=eta**4*m2;B=gg-p*p
    assert V==initial+(first*(1-p)-N*eta**3*(m2-m*m))**2/(N*(p-gg))
    assert V>= (first*(1-p))**2/(N*(p-gg)+B)
    print('thermal hidden rate, mean, variance, initial term',first,V,initial)
    # Riemann limit on E in [1,2], beta_h=1 and beta_c=2
    def box(n):
        mean=var=F(0)
        for j in range(n):
            z=1+(j+.5)/n
            x,y=exp(-z),exp(-2*z)
            a=(1+z)*(x+y)/((1+x)*(1+y)*n)
            u=z*a*tanh(z/2)
            mean+=u;var+=z*z*a-u*u
        return mean,var
    u,v=box(1000);r,s=box(10000)
    assert abs(u-r)<1e-6 and 0<s-v<.001
    print('continuum part, two meshes',*[round(x,8)for x in [u,v,r,s]])

def telegraph():
    k,a,b,eta,T=.7,1.,.6,.4,3.
    lam=2*k
    goal=a*T+2*eta**2*b**2*(T/lam-(1-exp(-lam*T))/lam**2)
    def u(s):return b*eta*(1-exp(-lam*s))/lam
    n=20000
    split=u(T)**2+sum((a+4*k*u((i+.5)*T/n)**2)*T/n for i in range(n))
    assert abs(split-goal)<1e-9
    print('telegraph (unit energy), covariance and projection',round(goal,8),round(split,8))

if __name__=='__main__':
    for n in (1,2,4,6):window(n)
    heat()
    telegraph()
    row=qtest(F(6),F(1),F(1,3))
    assert row[5]<row[2]<row[6]
    print('drive, current, variance rate, flux rate, correction, bound, naive, traffic')
    print(' '.join(map(str,row)))
