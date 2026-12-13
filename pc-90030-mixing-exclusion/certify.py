"""Check the finite inequalities in exclusion.md, plus the scalar end bounds.
Run python3 -B certify.py from this directory. No optimized (-O) mode.
Optional two integers select a subrange of horizontal indices for diagnostics.
"""
from flint import arb as A, arb_mat as Mat, acb as C, acb_mat as CM, ctx
from functools import lru_cache
import sys
import numpy as np
from scipy import linalg as la
from metric import propose,N
from thermal import schedule,gradient_bound,H,RMAX,ROWS,legendre_weight

if not __debug__: raise RuntimeError('Enable assertions')
ctx.prec=112
nu=A(1)/500

def adj(x):return x.conjugate().transpose()
def herm(x):return (x+adj(x))/2
def sub(x,I,J):
    cls=Mat if isinstance(x,Mat) else CM
    return cls([[x[i,j] for j in J] for i in I])
def diag(v):
    y=Mat(len(v),len(v))
    for i,t in enumerate(v): y[i,i]=t
    return y
def bd(a,b):
    n,m=a.nrows(),b.nrows()
    c=Mat(n+m,n+m)
    for i in range(n):
        for j in range(n): c[i,j]=a[i,j]
    for i in range(m):
        for j in range(m): c[i+n,j+n]=b[i,j]
    return c
def pos(B):
    # B encloses a Hermitian matrix. Any preconditioner giving a positive
    # strictly diagonally dominant congruence is sufficient.
    b=np.array(B.tolist(),dtype=complex)
    try:
        p=la.inv(la.cholesky((b+b.T.conj())/2))
    except la.LinAlgError:
        print('failed trial minimum',la.eigvalsh((b+b.T.conj())/2)[0],flush=True)
        raise
    P=CM(p.tolist())
    X=adj(P)*B*P
    for i,row in enumerate(X.tolist()):
        assert row[i].real>sum(z.abs_upper() for j,z in enumerate(row) if j!=i)

def bases(j,r):
    n=2*r+4
    I=Mat(n,n)
    Z=Mat(n,n)
    for l in range(n-1):
        I[l+1,l]=A(1)/(2*l+1)
        I[l,l+1]=-A(1)/(2*l+3)
        Z[l+1,l]=A(l+1)/(2*l+1)
        Z[l,l+1]=A(l+1)/(2*l+3)
    s=Mat(n,r)
    c=Mat(n,r)
    for l in range(r):
        s[2*l+j+2,l]=1
        if 2*l+j: c[2*l+j-1,l]=1
    a=I*s
    f=I*a
    h=I*c
    if j==0:h[0,0]=1
    return s,a,f,c,h,Z

@lru_cache(None)
def tab(j,r):
    s,a,f,c,h,Z=bases(j,r)
    n=s.nrows()
    D=diag([A(1)/(2*i+1) for i in range(n)])
    U=D-D*Z*Z
    B=diag([D[i,i] if i<2*r-2 else A(0) for i in range(n)])
    # Only positive terms are projected in the dissipation. Keep the
    # low test rows of L exactly for the metric correction.
    E=diag([A(1) if i<H else A(1)/10 for i in range(r)])
    d=bd(E*s.transpose()*D*s,E*c.transpose()*D*c)
    return (d,a.transpose()*B*a,f.transpose()*B*f,h.transpose()*B*h,
            a.transpose()*U*a,f.transpose()*U*f,h.transpose()*U*h,
            2*a.transpose()*D*Z*f,f.transpose()*D*h,h.transpose(),f)

def form(k,j,r):
    d,v,f,b,av,af,ab,s,c,ht,g=tab(j,r)
    M=bd(v+k*k*f,b)
    D=d+k*k*bd(2*v+k*k*f,b)
    w=-av-k*k*af-s
    # Only the top N rows of each parity component enter the correction.
    T=Mat(2*r,2*r)
    for i in range(r):
        for l in range(r):
            T[i,l]=w[i,l]
            T[i+r,l+r]=-ab[i,l]
            T[i,l+r]=c[i,l]/3
    return CM(M),CM(D*(-nu))+CM(T)*C(0,k),ht,g

def certificate(n,j,beta):
    k=A(n)/2
    r0=2*N+4
    s,a,f,c,h,Z=bases(j,N)
    assert s.nrows()==r0
    y=propose(n/2,j)
    assert np.array_equal(y,y.T.conj())
    Y=CM(y.tolist())
    pos(Y)
    r=RMAX
    sel=list(range(N))+list(range(r,r+N))
    M=sub(form(k,j,r)[0],sel,sel)
    pos(15*M-M*Y*M)
    lower=range(N,2*N)
    pos(sub((A(39)/25)*M-M*Y*M,lower,lower))
    # Dual norm of the correction on the modified energy space.
    Yeval=Y*(M.inv()+Y).inv()*Y
    V=Mat(r0,r0)
    for x,offset,weight in [((s+k*k*f)/2,0,2),(k*a,0,2),(c,N,1),(k*h,N,1)]:
        ix=range(offset,offset+N)
        V+=weight*x*sub(Yeval,ix,ix).real*x.transpose()
    for i,(r,rate,B) in enumerate(beta):
        m,L,ht,g=form(k,j,r)
        sel=list(range(N))+list(range(r,r+N))
        col=range(2*r)
        coupling=ht*B*g
        for a1,row in enumerate(coupling.tolist()):
            for b1,z in enumerate(row):
                L[a1+r,b1]=C(0,3*k*z)
        J=sub(m,col,sel)
        A0=rate*m-L
        test=herm(A0+J*Y*sub(A0,sel,col))
        try: pos(test)
        except Exception:
            print('failed',n,j,'time index',i,flush=True)
            raise
    return V

def main():
    full=len(sys.argv)==1
    first,last=(1,50) if full else map(int,sys.argv[1:])
    assert 1<=first<=last<=50
    # Check change of basis against exact Legendre orthogonality.
    gram=legendre_weight([A(1)],ROWS)
    for i,row in enumerate(gram.tolist()):
        for j,v in enumerate(row):
            assert abs(v-(A(1)/(2*i+1) if i==j else A(0)))<A('1e-18')
    beta=schedule()
    V=Mat(2*N+4,2*N+4)
    for n in range(first,last+1):
        for j in [0,1]:
            V+=certificate(n,j,beta)
        if n%5==0 or n==last:
            print('checked',first,'to',n,'both parities',len(beta),'knots',flush=True)
    G=gradient_bound(V)
    print('gradient majorant',G,flush=True)
    if full:
        assert G<165
        a=4*(A(2)*A('2.5e-12')).sqrt()
        assert 165*643*a<A(96)/100
        terminal=(A(77)/10)*a/(1-165*643*a)
        assert terminal<A(2)/1000
        assert (A(1)/10)*(A(1)/20)*(-A.pi()**2/20).exp()/4>terminal/(3*A(3).sqrt())
        print('norm bound at T',terminal)
        print('ALL CHECKS PASSED')
    else: print('Partial run only')

if __name__=='__main__': main()
