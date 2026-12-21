"""Integrated fluxes and independent one-pass waveform tests, standard library."""
import sys
from fractions import Fraction as Q
from math import sqrt, exp, expm1, pi, tanh, log, log1p
from cmath import exp as cexp
from random import Random

def close(a,b,tol=2e-9):
    assert abs(a-b)<tol*max(1.,abs(b)),(a,b)

def exact_solve(rows):
    # Clear row denominators first. Bareiss elimination keeps all pivots integral.
    from math import gcd
    def clear(row):
        d=1
        for x in row:
            d=d//gcd(d,x.denominator)*x.denominator
        return [x.numerator*(d//x.denominator) for x in row]
    a=[clear(row) for row in rows]
    n=len(a)
    prev=1
    for k in range(n-1):
        j=next(i for i in range(k,n) if a[i][k])
        a[k],a[j]=a[j],a[k]
        piv=a[k][k]
        for i in range(k+1,n):
            for c in range(k+1,n+1):
                a[i][c],rem=divmod(piv*a[i][c]-a[i][k]*a[k][c],prev)
                assert rem==0
            a[i][k]=0
        prev=piv
    # Back substitution with a common denominator.
    det=a[-1][-2]
    nums=[0]*n
    for k in reversed(range(n)):
        num=a[k][-1]*det-sum(a[k][j]*nums[j] for j in range(k+1,n))
        nums[k],rem=divmod(num,a[k][k])
        assert rem==0
    return [Q(x,det) for x in nums]

def solve(mat):
    # Solve with last column as right hand side. Complex matrices.
    n=len(mat)
    assert all(len(row)==n+1 for row in mat)
    for k in range(n):
        j=max(range(k,n),key=lambda i:abs(mat[i][k]))
        mat[k],mat[j]=mat[j],mat[k]
        c=mat[k][k]
        assert c!=0
        mat[k]=[x/c for x in mat[k]]
        for i in range(n):
            if i!=k and mat[i][k]!=0:
                c=mat[i][k]
                mat[i]=[a-c*b for a,b in zip(mat[i],mat[k])]
    return [row[-1] for row in mat]

def reciprocal(a,b):
    d=a*a+b*b
    return a/d,-b/d

def exact_band(N):
    # Unknowns E, y0, Re y1, Im y1, ..., Re yN, Im yN.
    # gamma=1, delta=3/N, g^2=1/N, kappa=Omega=1/N^2, xi=1.
    g2=Q(1,N)
    delta=3*g2
    w=k=g2*g2
    m=2*N+2
    J=range(-N,N+1)
    eq=[]
    rows=lambda: [Q(0)]*(m+1)
    index=lambda j: 2*abs(j) if j else 1
    row=rows()
    row[0]=row[-1]=Q(1)
    for j in J:row[index(j)]+=2*g2
    eq.append(row)
    for j in range(N+1):
        a,b=rows(),rows()
        a[0]=-Q(1)
        def term(t,x,y):
            i=index(t)
            a[i]+=x
            b[i]+=y
            if t:
                s=1 if t>0 else -1
                a[i+1]-=s*y
                b[i+1]+=s*x
        u,v=reciprocal(k/2,j*delta)
        a[-1],b[-1]=u/2,v/2
        term(j,(1+k)/2+w*w*u,j*delta+w*w*v)
        for l in J:
            x,y=reciprocal(k,(j-l)*delta)
            term(j,g2*x,g2*y)
            term(-l,g2*x,g2*y)
        eq.append(a)
        if j:eq.append(b)
        else:assert not any(b)
    sol=exact_solve(eq)
    E=sol[0]
    P={j:2*g2*sol[index(j)] for j in J}
    assert E>0 and min(P.values())>0 and E+sum(P.values())==1
    A=E+1/(4*w*w)
    for j in J:
        i=index(j)
        u,v=reciprocal(k/2,j*delta)
        im=sol[i+1]*(1 if j>0 else -1) if j else Q(0)
        A+=g2/w*(u*(1/(2*w)-w*sol[i])+v*w*im)
    L=A+E+sum(P.values())/k
    assert A*4*w*w*E>=1
    assert E<=(w*w/k+k/4)/g2
    # Use sum_{k=1}^N 2/k^2 exactly.
    S=sum(Q(2,j*j) for j in range(1,N+1))
    assert sum(P.values())-P[0]<=2*(S*k*g2*E+w*w)/delta**2
    return P[0],E,L

def full(N,site,theta=0.):
    # Solve AX+XA^dagger=-|initial><initial|, with all complex phases,
    # without taking account of reflection symmetry. X=integral xx^dagger.
    J=list(range(-N,N+1))
    m=2+len(J)
    rate=1./N**2
    a=[[0j]*m for _ in range(m)]
    a[0][1],a[1][0]=-rate,rate
    a[1][1]=-.5
    for r,j in enumerate(J,2):
        a[r][r]=-rate/2-3j*j/N
        a[r][1]=cexp(1j*((j+2)*site*2*pi/N+theta))/sqrt(N)
        a[1][r]=-a[r][1].conjugate()
    mat=[]
    for i in range(m):
        for j in range(m):
            row=[0j]*(m*m+1)
            for t in range(m):
                row[t*m+j]+=a[i][t]
                row[m*i+t]+=a[j][t].conjugate()
            row[-1]=-float(i==j==0)
            mat.append(row)
    X=solve(mat)
    j=J.index(0)+2
    return rate*X[(m+1)*j],X[m+1],sum(X[::m+1])

print("N   target beta    bright loss    side loss      mean time    mean/N^5")
for n in ([1,2,3,4,8,16]+([32] if '--extended' in sys.argv else [])):
    p,E,L=exact_band(n)
    print("%2d  %.9f    %.9f    %.9f   %11.4g   %.7f"%(n,p,E,1-E-p,L,L/n**5))
    if n<=3:
        for i in range(n):
            for x,y in zip(full(n,i,.115*i),(p,E,L)):close(x,float(y))
print("Exact rational balances passed. Direct complex matrix agreement at N=1,2,3.")

def gap(K,g,d,fixed=False):
    L=K+g
    b=K/L
    lo,hi=0.,d
    if not fixed and log(K/g)+L*d/2>0:
        for t in range(65):
            a=(lo+hi)/2
            if log1p(b*expm1(L*a))-(K*a+g*d)/2<0:lo=a
            else:hi=a
    a=hi
    r=exp(-(g*d+K*a)/2)
    c=-b*expm1(-L*a)
    w=-expm1(-(g*d+K*a)/2)/c
    if not fixed:
        for t in range(101):
            u=d*t/100
            assert -w*b*expm1(-L*u)+exp(-g*d-K*u)/r<=1.+1.e-9
    return a,r,c,w

def propagate(K,g,ds,fixed=False):
    b=K/(K+g)
    controls=[gap(K,g,d,fixed) for d in ds]+[(None,0.,b,1/b)]
    F=1/sum(w*w*c for a,r,c,w in controls)
    N=len(controls)
    # Each nonzero time piece is one orthogonal normalized exponential.
    f=[sqrt(F*c)*w for a,r,c,w in controls]
    dot=lambda x,y:sum(i*j for i,j in zip(x,y))
    close(dot(f,f),1.)
    v=[]
    for i in range(N):
        pulse=[0.]*i
        surv=1.
        for j in range(i,N):
            a,r,c,w=controls[j]
            pulse.append(surv*sqrt(c))
            if j<N-1:
                assert controls[j+1][3]+1.e-10>=r*w
                surv*=exp(-(K*a+g*ds[j])/2)
        v.append(pulse)
        close(dot(f,pulse)**2,F)
    P=[dot(x,x) for x in v]
    V=1.
    for i in range(N):
        r=1.
        for j in range(i+1,N):
            r*=controls[j-1][1]
            vis=dot(v[i],v[j])**2/(P[i]*P[j])
            close(vis,r*r*P[j]/P[i])
            if fixed:close(vis,exp(-(K+g)*sum(ds[i:j])))
            V=min(V,vis)
    if fixed:close(F,b/(1+sum(tanh((K+g)*d/4) for d in ds)))
    else:assert F+1.e-10>=b*exp(-g*sum(ds))
    return F,min(P),V

rng=Random(6740)
for K,g in [(.1,1.),(.4,1.),(1.,1.),(1.,.01),(3.,.02)]:
    for j in range(30):
        ds=[10**rng.uniform(-4,.85) for i in range(6)]
        assert propagate(K,g,ds)[0]+1.e-10>=propagate(K,g,ds,True)[0]
print("150 unequal-gap arrays. All site projections, pairs and tangent grid passed.")
print("One-pass K=1 gamma=.01 gap=.3, fixed and tunable (worst projection, port, HOM)")
for n in (2,8,32,64):
    print(n," ".join("%.7f"%x for f in (True,False) for x in propagate(1.,.01,[.3]*(n-1),f)))
print("PASS")
