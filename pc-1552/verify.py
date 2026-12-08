"""PC-1552. Integer polynomial and outward-interval certificate, standard Python >= 3.9."""
from fractions import Fraction as Q
from math import comb, factorial as fact, gcd
from itertools import product
from functools import reduce

if not __debug__:
    raise RuntimeError("Run without -O: assertions are part of the certificate.")
# States are unnormalised creation monomials. All matrix entries are real at zero detuning.
F = [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
norm = [fact(i)*fact(j) for i,j in F]
def sector(q):
    return [(i,j) for i,f in enumerate(F) for j,g in enumerate(F) if sum(f)-sum(g)==q]
def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]
def zero(m,n):
    return [[0]*n for _ in range(m)]
def mv(m,v):
    return [sum(a*b for a,b in zip(r,v)) for r in m]
def mm(a,b):
    bt=list(zip(*b))
    return [[sum(x*y for x,y in zip(r,c)) for c in bt] for r in a]
def tr(a):
    return sum(r[i] for i,r in enumerate(a))
def ops(t,scaled=False):
    # Integer multiples of the pulse operators. Common denominator 55*25*(1+t^2)^2.
    c,s,h=1-t*t,2*t,1+t*t
    U=zero(6,6)
    U[0][0]=h*h
    U[1][1:3]=[c*h,-s*h]
    U[2][1:3]=[s*h,c*h]
    U[3][3:]=[c*c,-c*s,s*s]
    U[4][3:]=[2*c*s,c*c-s*s,-2*c*s]
    U[5][3:]=[s*s,c*s,c*c]
    P=zero(6,6)
    for i,b in enumerate([44,35,44,55,55,55]): P[i][i]=b
    G=zero(6,6)
    G[1][0]=33
    G[3][1]=30
    G[4][2]=33
    T=[zero(6,6) for _ in range(3)]
    for j,(a,b) in enumerate(F):
        for k in range(b+1):
            T[k][F.index((a,b-k))][j]=comb(b,k)*3**(b-k)*4**k*5**(2-b)
    denom=1375*h*h
    out=[]
    for g in [P,G]:
        v=mm(U,g)
        for l in T:
            Y=mm(l,v)
            out.append(Y if scaled else [[x/denom for x in row] for row in Y])
    return out
def channel(A,q):
    ij=sector(q)
    return [[sum(fact(l%3)*K[u][i]*K[v][j] for l,K in enumerate(A))
             for i,j in ij] for u,v in ij]
def powers(M,n):
    T=eye(len(M))
    p=[len(M)]
    for _ in range(n):
        T=mm(T,M)
        p.append(tr(T))
    return p

def bareiss(a):
    A=[r[:] for r in a]
    sg=prev=1
    n=len(A)
    for k in range(n-1):
        if not A[k][k]:
            j=next((i for i in range(k+1,n) if A[i][k]),None)
            if j is None:return 0
            A[j],A[k]=A[k],A[j]
            sg=-sg
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=A[k][k]*A[i][j]-A[i][k]*A[k][j]
                A[i][j],rem=divmod(v,prev)
                assert rem==0
        prev=A[k][k]
    return sg*A[-1][-1]
def discriminant_sample(t):
    s=powers(channel(ops(t,True),1),14)
    return bareiss([s[k:k+8] for k in range(8)])
def value(p,x):
    y=0
    for z in reversed(p):y=y*x+z
    return y
def discriminant():
    # Degree <= 448 in t, even. Reconstruct the integer polynomial in x=t^2.
    x=[i*i for i in range(225)]
    a=[discriminant_sample(i) for i in range(len(x))]
    for d in range(1,len(x)):
        for j in range(len(x)-1,d-1,-1):
            a[j],rem=divmod(a[j]-a[j-1],x[j]-x[j-d])
            assert rem==0
    p=[a[-1]]
    for j in range(len(a)-2,-1,-1):
        p=[b-x[j]*c for b,c in zip([0]+p,p+[0])]
        p[0]+=a[j]
    assert value(p,225**2)==discriminant_sample(225)
    for _ in range(164):
        u=[]
        for v in p[:-1]:u.append(v-(u[-1] if u else 0))
        assert u[-1]==p[-1]
        p=u
    g=reduce(gcd,p)
    assert len(p)==61 and p[0] and p[-1] and sum(p)
    return [v//g for v in p]
def bern(p):
    # Bernstein coefficients on [0,1], times a common positive n!
    n=len(p)-1
    return [sum(p[j]*(comb(i,j)*fact(j)*fact(n-j)) for j in range(i+1)) for i in range(n+1)]
def bisect(b):
    d=len(b)-1
    L=[];R=[]
    for j in range(d+1):
        L.append(b[0]*2**(d-j));R.append(b[-1]*2**(d-j))
        b=[x+y for x,y in zip(b,b[1:])]
    return L,R[::-1]
def upper(b,depth=24):
    assert b[0] and b[-1]   # no zero at any subdivision boundary
    s=[x>0 for x in b if x]
    v=sum(i!=j for i,j in zip(s,s[1:]))
    if v<2:return v
    assert depth>0
    return sum(upper(c,depth-1) for c in bisect(b))
def rootboxes():
    p=discriminant()
    assert upper(bern(p))==6
    # Isolate using the proven root count and exact tests on t, not a numerical root solver.
    seeds=[(5,6),(36,37),(137,138),(141,142),(5711,5712),(5714,5715)]
    intervals=[]
    for a,b in seeds:
        d=10000 if a>=1000 else 1000
        l=Q(a,d);r=Q(b,d)
        assert (not intervals or l>intervals[-1][1]) and 0<l<r<1
        def sign(t):
            u,v=t.numerator**2,t.denominator**2
            acc=p[-1];scale=1
            for k in reversed(p[:-1]):
                scale*=v
                acc=acc*u+k*scale
            assert acc
            return acc>0
        sl=sign(l)
        assert sl!=sign(r)
        for _ in range(236):
            m=(l+r)/2
            if sign(m)==sl:l=m
            else:r=m
        intervals.append((l,r))
    return intervals

# Outward-rounded intervals. Endpoints stored as integers in units 10^(-155).
DIGITS=155
S=10**DIGITS
def floorq(x):
    q=Q(x)*S
    return q.numerator//q.denominator
def iv(x):
    return x if isinstance(x,I) else I(x)
class I:
    __slots__=('l','h')
    def __init__(self,a,b=None):
        if isinstance(a,int) and b is None:self.l=self.h=a*S
        else:
            self.l=floorq(a)
            self.h=-floorq(-(a if b is None else b))
            assert self.l<=self.h
    @classmethod
    def raw(cls,l,h):
        z=cls.__new__(cls);z.l=l;z.h=h
        return z
    def __neg__(x):return I.raw(-x.h,-x.l)
    def __add__(x,y):
        y=iv(y);return I.raw(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        if isinstance(y,int):
            return I.raw(x.l*y,x.h*y) if y>=0 else I.raw(x.h*y,x.l*y)
        y=iv(y)
        v=[x.l*y.l,x.h*y.l,x.l*y.h,x.h*y.h]
        return I.raw(min(v)//S,-((-max(v))//S))
    __rmul__=__mul__
    def inv(x):
        assert x.l*x.h>0
        return I.raw((S*S)//x.h,-((-S*S)//x.l))
    def __truediv__(x,y):return x*iv(y).inv()
    def __rtruediv__(x,y):return x.inv()*y
    def mag(x):
        return min(abs(x.l),abs(x.h)) if x.l*x.h>0 else 0
    def contains_zero(x):return x.l<=0<=x.h
    def show(x,n=12):
        # Certify displayed decimal by checking rounding on both endpoints.
        a,b=round(Q(x.l,S)*10**n),round(Q(x.h,S)*10**n)
        assert a==b,(a,b)
        return ('-' if a<0 else '')+str(abs(a)//10**n)+'.'+str(abs(a)%10**n).zfill(n)
    def bound(x):
        assert x.mag()>0
        return len(str(x.mag()))-1-DIGITS

def solve(A,b):
    B=[list(map(iv,r))+[iv(y)] for r,y in zip(A,b)]
    n=len(b)
    for i in range(n):
        k=max(range(i,n),key=lambda h:B[h][i].mag())
        B[i],B[k]=B[k],B[i]
        w=B[i][i].inv()
        for h in range(i+1,n):
            v=B[h][i]*w
            for j in range(i+1,n+1):B[h][j]-=v*B[i][j]
    x=[0]*n
    for i in range(n-1,-1,-1):
        x[i]=(B[i][-1]-sum(B[i][j]*x[j] for j in range(i+1,n)))/B[i][i]
    return x
def coeff(s):
    c=[I(1)]
    for k in range(1,len(s)):
        c.append(-sum(c[j]*s[k-j] for j in range(k))/k)
    return c
def stable(c):
    while len(c)>1:
        c=[a/c[0] for a in c]
        v=c[-1]
        assert -S<v.l<=v.h<S
        c=[a-v*b for a,b in zip(c[:-1],c[:0:-1])]
def fixed(A):
    M=channel(A,0)
    n=len(M)
    c=coeff(powers(M,n))
    d=[sum(c[:j]) for j in range(1,n+1)]
    assert sum(c).contains_zero()
    stable(d)                       # quotient by z-1
    stable(coeff(powers(channel(A,2),3)))
    L=[[int(i==j)-v for j,v in enumerate(row)] for i,row in enumerate(M)]
    L[0]=[norm[i] if i==j else 0 for i,j in sector(0)]
    x=solve(L,[1]+[0]*(n-1))
    rho=zero(6,6)
    for (i,j),v in zip(sector(0),x):rho[i][j]=v
    return rho
def kick(rho):
    # Coefficient of charge +1 in [P(a^dagger-a)P,rho].
    vals=[]
    for i,j in sector(1):
        a,b=F[i];c,d=F[j]
        x=rho[F.index((a-1,b))][j] if a else 0
        y=c*rho[i][F.index((c-1,d))] if c else 0
        vals.append(x-y)
    return vals
def check_ep(t):
    A=ops(t)
    M=channel(A,1)
    s=powers(M,14)
    c=coeff(s[:9])
    stable(c)
    # Recover the monic polynomial of the seven distinct eigenvalues.
    q=solve([s[i:i+7] for i in range(7)],[-v for v in s[7:14]])
    z=s[1]+q[-1]
    assert value(c[::-1],z).contains_zero()
    assert value([(8-k)*c[k] for k in range(8)][::-1],z).contains_zero()
    # adj(zI-M) by characteristic polynomial recurrence.
    B=eye(8)
    for k in range(1,8):
        B=mm(M,B)
        for i in range(8):B[i][i]+=c[k]
        if k==1:adj=[[z*int(i==j)+B[i][j] for j in range(8)] for i in range(8)]
        else:adj=[[z*adj[i][j]+B[i][j] for j in range(8)] for i in range(8)]
    Y=mm(M,adj)
    idx=sector(1)
    detuning=-sum(Y[k][k]*(F[i][1]-F[j][1]) for k,(i,j) in enumerate(idx))
    assert detuning.mag()>0
    def test(rho):
        v=mv(Y,kick(rho))
        return sum(w*norm[i] for (i,j),w in zip(idx,v)
                   if F[i][1] and F[j]==(F[i][0],F[i][1]-1))*4/3
    u=test(fixed(A))
    probes=[]
    for i in [1,2]:
        a=zero(6,6);a[i][i]=1
        probes.append(test(a))
    assert min(v.mag() for v in [u]+probes)>0
    print('t',t.show(14),'  pole',z.show(12),'  power-10 lower exponents',
          *(v.bound() for v in (detuning,u,*probes)))

class D:
    """First-order jet in t with interval coefficients."""
    __slots__=('v','d')
    def __init__(self,x,dx=0):
        if isinstance(x,D):
            self.v,self.d=x.v,x.d
        else:self.v,self.d=iv(x),iv(dx)
    def __add__(x,y):
        y=D(y);return D(x.v+y.v,x.d+y.d)
    __radd__=__add__
    def __neg__(x):return D(-x.v,-x.d)
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        y=D(y);return D(x.v*y.v,x.v*y.d+x.d*y.v)
    __rmul__=__mul__
    def __truediv__(x,y):
        y=D(y)
        q=x.v/y.v
        return D(q,(x.d-q*y.d)/y.v)
    def __rtruediv__(x,y):return D(y)/x

class P:
    """Polynomials in x=1-eta, coefficients increasing in degree."""
    def __init__(self,x=0):
        self.c=x.c if isinstance(x,P) else [D(a) for a in (x if isinstance(x,list) else [x])]
    def __add__(x,y):
        a=x.c;b=P(y).c
        return P([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))])
    __radd__=__add__
    def __neg__(x):return P([-a for a in x.c])
    def __sub__(x,y):return x+(-y)
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        a=x.c;b=P(y).c;c=[0]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):c[i+j]+=u*v
        return P(c)
    __rmul__=__mul__
    def base(x):return P([z.v for z in x.c])
    def tangent(x):return P([z.d for z in x.c])
    def at(x,arg):return value(x.c,D(arg)).v
def positive(p):
    # A strictly positive Bernstein certificate is sufficient. No grid test.
    def prove(b,n):
        if min(v.l for v in b)>0:return
        assert n>0 and b[0].l>0 and b[-1].l>0, 'positivity not certified'
        for c in bisect(b):prove(c,n-1)
    prove(bern([z.v for z in p.c]),14)
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**j*a*det([r[:j]+r[j+1:] for r in A[1:]]) for j,a in enumerate(A[0]))

def paths(t,probe):
    """Partial trace over the two gain atoms and final intracavity state."""
    A=ops(D(t,1))
    R={};G={}
    for p,q,f in product(range(2),range(2),range(6)):
        data={}
        for j,k in product(range(3),repeat=2):
            amp=damp=0
            for m in range(6):
                v=A[3*q+k][f][m]*A[3*p+j][m][probe]
                amp+=v
                damp+=v*(F[m][1]+j+F[f][1]+k)
            data[j,k]=(amp,damp)
        for a,(u,du) in data.items():
            for b,(v,dv) in data.items():
                if sum(a)!=sum(b) or sum(a)>3:
                    assert (u*v).v.contains_zero() and (du*v-u*dv).v.contains_zero()
                    continue
                R[a,b]=R.get((a,b),0)+u*v*norm[f]
                G[a,b]=G.get((a,b),0)+(du*v-u*dv)*norm[f]
    tr0=sum(fact(i)*fact(j)*v for ((i,j),b),v in R.items() if (i,j)==b)
    assert (tr0.v-1).contains_zero() and tr0.d.contains_zero()
    return R,G
def atten(M,a,b):
    # Undetected photon counts are equal on ket and bra. eta^r removed.
    co=[D(0) for _ in range(4-sum(a))]
    for l,k in product(range(3),repeat=2):
        if l+k>=len(co):continue
        x=(a[0]+l,a[1]+k); y=(b[0]+l,b[1]+k)
        if (x,y) in M:
            co[l+k]+=M[x,y]*(fact(l)*fact(k)*comb(x[0],l)*comb(y[0],l)*comb(x[1],k)*comb(y[1],k))
    return P(co)
def qfi(t,probe):
    r0,g0=paths(t,probe)
    N,Z=P(0),P(1)
    normpoly=P(0)
    eta=P([1,-1])
    power=P(1)
    for r,idx in enumerate([[(0,0)],[(0,1),(1,0)],[(0,2),(1,1),(2,0)],[(1,2),(2,1)]]):
        W=[fact(j)*fact(k) for j,k in idx]
        n=len(W)
        R=[[atten(r0,a,b) for b in idx] for a in idx]
        G=[[atten(g0,a,b) for b in idx] for a in idx]
        normpoly+=sum(row[i]*W[i] for i,row in enumerate(R))*(power*eta if r>0 else P(1))
        if r<3:
            for k in range(1,n+1):positive(det([row[:k] for row in R[:k]]))
        if r==0:continue
        edges=[(i,j) for i in range(n) for j in range(i+1,n)]
        h=[G[i][j] for i,j in edges]
        L=[[R[i][k]*(W[k]*(l==j))-R[i][l]*(W[l]*(k==j))+
            R[l][j]*(W[l]*(i==k))-R[k][j]*(W[k]*(i==l))
            for k,l in edges] for i,j in edges]
        den=det(L)
        positive(den)
        num=P(0)
        for e,(i,j) in enumerate(edges):
            C=[row[:e]+[rhs]+row[e+1:] for rhs,row in zip(h,L)]
            num+=det(C)*h[e]*(4*W[i]*W[j])
        N,Z=N*den+power*num*Z,Z*den
        power*=eta
    assert all(v.v.contains_zero() and v.d.contains_zero() for v in (normpoly-1).c)
    return N,Z
def ratio(X,x=0):
    n,d=X
    return n.at(x)/d.at(x)
def beats(X,Y,k=Q(1)):
    n,d=X;m,b=Y
    positive(n*b-d*m*k)
def slope(X,sign):
    n,d=X
    positive((n.tangent()*d.base()-d.tangent()*n.base())*sign)
def main():
    boxes=rootboxes()
    print('6 and only 6 repeated-root couplings on 0 <= t <= 1')
    print('Exponents refer to |p_phi|, |response numerator| at stationarity, A and B.')
    ts=[I(l,r) for l,r in boxes]
    for t in ts:check_ep(t)
    ta,tb=I(Q(13,25)),I(Q(1,500))
    for t in [ta,tb]:
        assert all(t.h<p.l or t.l>p.h for p in ts)
        X=ops(t)
        stable(coeff(powers(channel(X,1),8)))
        fixed(X)
    results=[]
    for t in ts+[ta,tb]:
        results.append([qfi(t,probe) for probe in (1,2)])
    print('QFI at eta=1, then eta=1/2 (A, B in each pair)')
    for t,pair in zip(ts+[ta,tb],results):
        print(t.show(14),*( (ratio(obj,x)*(1-x)).show(12)
              for x in (Q(0),Q(1,2)) for obj in pair))
    for i,(a,b) in enumerate(results[:6]):
        slope(a,1 if i<4 else -1)
        slope(b,-1)
        beats(results[6][0],a,Q(101,100))
        beats(results[7][1],b,Q(100003,100000))
    beats(results[6][0],results[3][0],Q(69,10))
    beats(results[3][1],results[6][1],Q(11,2))
    print('All 0 < eta <= 1: slope signs A ++++--, B ------')
    print('Regular/each EP: A > 1.01 at 13/25, B > 1.00003 at 1/500')
    print('Versus EP 4: regular 13/25 wins on A by > 6.9x, loses on B by > 5.5x')
    import sys,runpy
    from pathlib import Path
    ext=runpy.run_path(str(Path(__file__).with_name('reference.py')))
    ext['prove'](sys.modules[__name__],ts,results[7][1])
    print('PASS')
if __name__=='__main__':main()
