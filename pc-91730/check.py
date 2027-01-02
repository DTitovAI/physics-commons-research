"""Diagnostics only. Exact flux coefficients, then an independent decimal Ritz pencil."""
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import factorial
getcontext().prec = 66

def base_test():
    # Trial series J_0(omega sqrt(tau x)) on the left of a flat triangle.
    for tau in [F(1,2),F(1,10),F(1,10000)]:
        for omega in [F(3,2),F(9,2),F(38,5)]:
            a=[(-omega**2*tau/4)**n/factorial(n)**2 for n in range(23)]
            for n in range(22):
                assert -(n+1)**2*a[n+1]/tau==2*(omega**2/8)*a[n]
            assert (omega**2/8)/F(1,2)**2==omega**2/2
    print("Unit-base ODE and perimeter conversion, 198 exact coefficient tests OK")

def exact_flux():
    # Integrate over -1/2 < z < 1/2, from the moving cut up to a common top.
    # Strip width is one. The integral of z^2 is 1/12.
    for t in [F(1,1000), F(1,3), F(2,3), F(9,10), F(999,1000)]:
        k,l=2*t/(1-t*t),(1+t*t)/(1-t*t)
        assert 1+k*k==l*l
        def terms(k,l):
            d=l/2
            excluded=4*((d**3+3*d*k**2/12)/3+d/12)
            start=[d-k/2,d+k/2]
            sides=-sum(x/4-x**3/3 for x in start)
            cut=l*((1-k*k)/12-d*d)
            return -excluded,sides+cut
        A,B=terms(k,l)
        a,b=terms(F(0),F(1))
        assert A-a==-(l**3-1)/3
        assert A-a-2*(B-b)==-(l**3-2*l+1)/3<0
    print("Direct end coefficient checked exactly on 5 rational slopes")

def mat(w,k,deg):
    # Perimeter two. Vertices are listed counterclockwise.
    c=1/((1+w*w/4).sqrt()+w*(1+k*k).sqrt()/2)
    xm,xp=c*(1-k*w/2),c*(1+k*w/2)
    v=[(D(0),D(0)),(xm,-w*xm/2),(xp,w*xp/2),(D(0),D(0))]
    size=2*deg+1
    a=[[D(0)]*size for _ in range(size)]
    b=[[D(0)]*size for _ in range(size)]
    # Polynomial coefficients in affine edge coordinate. Use the real and
    # imaginary parts of (x+iy)^j. On an oriented edge (dx,dy), the
    # normal derivative times ds is the tangential derivative of its conjugate.
    def integral(p,q):
        return sum((u*z/(i+j+1) for i,u in enumerate(p) for j,z in enumerate(q)),D(0))
    def deriv(p):
        return [i*x for i,x in enumerate(p) if i]
    P=D(0)
    for (x,y),(X,Y) in zip(v,v[1:]):
        dx,dy=X-x,Y-y
        length=(dx**2+dy**2).sqrt()
        P+=length
        u,t=[D(1)],[D(0)]
        psi,flux=[u],[[]]
        for _ in range(deg):
            r=[D(0)]*(len(u)+1)
            s=r.copy()
            for i,(a0,b0) in enumerate(zip(u,t)):
                r[i]+=x*a0-y*b0
                s[i]+=y*a0+x*b0
                r[i+1]+=dx*a0-dy*b0
                s[i+1]+=dy*a0+dx*b0
            u,t=r,s
            psi.extend([u,[z/w for z in t]])
            flux.extend([deriv(t),[-z/w for z in deriv(u)]])
        for i,row in enumerate(psi):
            for j,col in enumerate(psi):
                a[i][j]+=integral(row,flux[j])/w
                b[i][j]+=integral(row,col)*length
    assert abs(P-2)<D('1e-55')
    assert max(abs(a[i][j]-a[j][i]) for i in range(size) for j in range(size))<D('1e-42')
    return a,b

def count(a,b,t):
    # Exact inertia formula evaluated in decimal arithmetic at points
    # off pivots. Use only the lower triangle. Includes the constant.
    n=len(a)
    c=[[a[i][j]-b[i][j]*t for j in range(i+1)] for i in range(n)]
    neg=0
    for i in range(n):
        pivot=c[i][i]
        assert pivot
        neg+=pivot<0
        for j in range(i+1,n):
            mult=c[j][i]/pivot
            for k in range(i+1,j+1):
                c[j][k]-=mult*c[k][i]
    return neg

def pair(w,k,degree):
    a,b=mat(w,k,degree)
    def eig(j):
        L,U=D("0.5"),D("9")
        assert count(a,b,L)<=j<count(a,b,U)
        for _ in range(101):
            x=(L+U)/2
            if count(a,b,x)>j:U=x
            else:L=x
        return (L+U)/2
    return eig(1),eig(2)

def bessel(j,x):
    return sum((-1)**i*(x/2)**(2*i+j)/(factorial(i)*factorial(i+j)) for i in range(60))

def root(j,L,U):
    L,U=D(L),D(U)
    y=bessel(j,L)
    assert y*bessel(j,U)<0
    for _ in range(110):
        x=(L+U)/2
        if y*bessel(j,x)<0:U=x
        else:L=x
    return (L+U)/2

base_test()
exact_flux()
z0,z1,z2=root(0,2,3),root(1,3,4),root(1,7,8)
mu=[z1*z1/8,z2*z2/8]
print("Limit ratios (broad, sharp)",*(format(y,'.10f') for y in ((z1/z0)**2,(z2/z1)**2)))
print("Scaled sharp limits",*(format(y,'.12f') for y in mu))
print("Degree, w, shear, -2 delta(nu_j)/(mu_j^2 w^3) for j=1,2, direct coefficient")
for degree in (8,11):
    for w in map(D,["0.02","0.005","0.001"]):
        base=pair(w,D(0),degree)
        for k in map(D,["0.05","1","4"]):
            l=(1+k**2).sqrt()
            lower=(l**3-2*l+1)/3
            tilted=pair(w,k,degree)
            c=[-2*(u-v)/(w**3*m**2) for u,v,m in zip(tilted,base,mu)]
            print(degree,w,k,*(format(x,'.9f') for x in (*c,lower)),flush=True)
            assert min(c)>0 and tilted[1]*base[0]<base[1]*tilted[0]
            if w==D('0.001'):
                assert min(c)>lower*D('0.97')
                assert abs(c[0]/c[1]-1)<D('0.03')
print("Extra matched-frequency tests, w, k, relative first error, positive ratio gap")
for w,k in [(D("0.005"),D("0.00001")),(D("0.001"),D("0.00001")),
            (D("0.0025"),D("10")),(D("0.000625"),D("20"))]:
    a1,a2=pair(w,k,11)
    w0=w
    for _ in range(3):
        b1,b2=pair(w0,D(0),11)
        w0=w*a1/b1
    b1,b2=pair(w0,D(0),11)
    error=abs((w0*b1-w*a1)/(w*a1))
    gap=b2/b1-a2/a1
    assert gap>1000*error
    print(w,k,format(error,'.4e'),format(gap,'.5e'))
print("All finite sign tests passed. These pencils do not certify a global numerical cutoff.")
