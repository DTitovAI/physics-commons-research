"""Auxiliary finite checks for PC-91449, Python 3 standard library."""
from fractions import Fraction as Q
from itertools import permutations
from math import pi, sqrt, exp, erfc

def finite(m, shift):
    # Index each species by its own bit mask. Reflection at both ends.
    gamma = Q(2,7)
    M = range(m)
    C = [[Q(1,shift+i+j) + Q(2,(i+3)*(j+3)) for j in M] for i in M]
    z = [(x,y) for x in range(1<<m) for y in range(1<<m)
         if bin(x).count("1")==bin(y).count("1")]
    def nbr(i):
        return [j for j in (i-1,i+1) if j in M]
    dot = [[sum(C[k][j]-C[i][j] for k in nbr(i))
              +sum(C[i][k]-C[i][j] for k in nbr(j))
              +gamma*(C[i][0]+int(i==0))*(C[0][j]+int(j==0))
            for j in M] for i in M]
    c=C[0][0]
    A={}; dA={}
    for x,y in z:
        a,b=Q(0),Q(0)
        for J in permutations(j for j in M if y>>j&1):
            p,q=Q(1),Q(0)
            for i,j in zip([i for i in M if x>>i&1],J):
                p,q=p*C[i][j],q*C[i][j]+p*dot[i][j]
            a+=p
            b+=q
        A[x,y]=a
        dA[x,y]=b+gamma*c*a
    def flip(pair):
        x,y=pair
        return (x^1,y^1) if (x^y)&1==0 else pair
    def moves(pair):
        for side,mask in enumerate(pair):
            for i in range(m-1):
                if mask>>i&3 in (1,2):
                    new=list(pair)
                    new[side]^=3<<i
                    yield tuple(new)
    def H(a):
        return {p:sum(a[q]-a[p] for q in moves(p))+gamma*a[flip(p)] for p in z}
    def mark(pair, factors):
        if not factors: return A.get(pair,Q(0))
        side,row=factors[0]
        total=Q(0)
        for j,v in enumerate(row):
            if v and (pair[side]>>j)&1:
                r=list(pair)
                r[side]^=1<<j
                total+=v*mark(tuple(r),factors[1:])
        return total
    def bit(side,i):
        return (side,[int(j==i) for j in M])
    x,y=bit(0,0),bit(1,0)
    u,v=(1,C[0]),(0,C[0])
    free=H(A)
    R={}
    for p in z:
        def P(*args):return mark(p,args)
        bulk=0
        for side in (0,1):
            for i in range(m-1):
                d=(1-side,[C[i][j]-C[i+1][j] for j in M])
                bulk+=P(bit(side,i),bit(side,i+1),d,d)
        bd=2*c*(P(x,u)+P(y,v))+P(x,u,u,v)+P(y,u,v,v)+2*(c*P(x,y)+P(x,y,u,v))
        excess=P(x,y,u,u,v,v)+4*c*P(x,y,u,v)+2*c*c*P(x,y)
        R[p]=bulk+gamma*(bd-excess)
        assert dA[p]-free[p]==R[p]>=0
        if (p[0]|p[1])&1==0:assert A[flip(p)]==c*A[p]+P(u,v)
        if p[0]&p[1]&1:assert A[flip(p)]==P(x,y)
    f={p:Q((p[0]+5*p[1]+1)%17,17) for p in z}
    a={p:f[p]*A[p] for p in z}
    da=H(a)
    B={p:A[p]*Q(1+2*p[0]+p[1],30) for p in z}
    S={p:Q(1,3)*R[p] for p in z}
    HB=H(B)
    lhs=sum((2*f[p]*da[p]-f[p]**2*dA[p])*B[p]-f[p]**2*A[p]*(HB[p]+S[p]) for p in z)
    cost=sum(B[p]*(sum(A[q]*(f[p]-f[q])**2 for q in moves(p))+
                   gamma*A[flip(p)]*(f[p]-f[flip(p)])**2) for p in z)
    assert lhs==-cost-sum(f[p]**2*(R[p]*B[p]+S[p]*A[p]) for p in z)
    return len(z)

print("exact configuration checks",sum(finite(m,k) for m in (2,3,4) for k in (2,3,5)))

def profiles(n):
    # Midpoint collocation. Integrate the weak singularity and the heat source
    # exactly on each step with the source replaced by its cell value.
    kernel=[2*sqrt(2/(n*pi))]+[2*(sqrt((i+.5)/n)-sqrt((i-.5)/n))/sqrt(pi)
                                 for i in range(1,n)]
    phi=[1.]*n
    for _ in range(30):
        y=[sum(kernel[abs(i-j)]*v for j,v in enumerate(phi)) for i in range(n)]
        lam=sqrt(sum(v*v for v in y)/n)
        phi=[v/lam for v in y]
    def line(x):
        A=B=0.
        v=[];d=[]
        for i in range(1,n+1):
            b=erfc(x/(2*sqrt(i/n)))
            a=2*sqrt(i/(n*pi))*exp(-x*x*n/(4*i))-x*b
            v.append(a-A)
            d.append(B-b)
            A,B=a,b
        return ([0.]+[sum(q*phi[i-1-j] for j,q in enumerate(v[:i])) for i in range(1,n+1)],
                [0.]+[sum(q*phi[i-1-j] for j,q in enumerate(d[:i])) for i in range(1,n+1)])
    b,_=line(0.)
    V=[2*f*b[n-i]**2*(f+b[n-i])/lam for i,f in enumerate(b)]
    m=[0.]*(n+1)
    J=[0.]*(n+1)
    step=4/n
    for k in range(2*n):
        F,D=line((k+.5)*step)
        for i,u in enumerate(F):
            p=u*F[n-i]
            m[i]+=step*p
            J[i]+=step*p*p
            V[i]+=step*2*u*u*D[n-i]**2
    # Integrate the independent derivative identities from zero.
    error1=error2=mass=coll=0.
    for i in range(1,n+1):
        mass+=sum(b[n-k]**2-b[k]**2 for k in (i-1,i))/(2*lam*n)
        coll+=sum(V[k]-V[n-k] for k in (i-1,i))/(2*n)
        error1=max(error1,abs(mass-m[i]))
        error2=max(error2,abs(coll-J[i]))
    print("mesh %d, g %.7f, B %.7f, mass err %.2e, reversal err %.2e" %
          (n,1/lam,sum(V)/n,error1,error2))

print("numerical diagnostics only, no error certification")
for n in (32,64,128):
    profiles(n)
