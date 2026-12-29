"""Rational scalar certificates and independent finite-dimensional tests.
Use Python with NumPy. Matrix tests diagnose mistakes, not universal proofs.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
import numpy as np
def mm(left,right):
    pattern={(1,1):"i,i->",(1,2):"i,ij->j",(2,1):"ij,j->i",(2,2):"ij,jk->ik"}
    return np.einsum(pattern[(left.ndim,right.ndim)],left,right,optimize=False)
import itertools as it

if not __debug__:
    raise SystemExit("Assertions are required")
t = (1+sqrt(17))/4
def scalar():
    t_hi = F(1280777,10**6)
    assert (4*t_hi-1)**2 > 17
    s0 = F(49,3200)
    d = F(57,10000)
    assert 2*s0 == F(7,40)**2
    assert F(7,40)+F(47,10000)<F(9,50)
    V = sum(t_hi/2/(1-d+t_hi*(F(1,2)+p)) for p in (1-s0,s0,0))
    assert V < 1 and 8*(47*t_hi)**2 < 9*57**2
    g = F(332,1000)
    assert F(1,3)-F(1,1000) > g and g*g*9 > F(8,9)
    assert (10*g)**4 > 120
    eps,c=F(1,100000),F(3,1250)
    assert 20*eps**2 < g*g and 10*c < g
    assert F(11,3)+eps < F(37,10)
    assert 4+F(37,10)*(20+100*eps) < 79 and 79*eps < F(7,20)*c
    L = 1-F(1,1000)-40*c/3
    assert L == F(967,1000) and (F(7,3)/L-1)**2 < 2
    assert F(4,3)**2<2*(1-F(1,1000))**2
    k,z = F(17,5000),F(7,4000)
    assert t_hi**2<2*(1-k)**2 and 8*z**2<9*(k-z)**2
    assert (t_hi+2*z)**2 < 2*(1-k)**2
    assert F(2,3)**2 < F(1,2) < F(3,4)**2
    print("Rational certificates OK. Path Schur slack >",round(float(1-V)*1e9-1)/1e9)
    print("Projector radii: uniform path 0.0047, flat %.10f, signs %.10f, positive-margin %.10f" %
          (3*(1/t-2/3)/sqrt(8),3*float(k)/(t*sqrt(8)),3*(1/t-1/sqrt(2))/sqrt(8)))

I = np.eye(9,dtype=complex)
K = I - np.outer(np.eye(3).reshape(-1),np.eye(3).reshape(-1))/3
edges=list(combinations(range(3),2))
central=np.ix_([0,4,8],[0,4,8])
eig=np.linalg.eigvalsh
norm=np.linalg.norm
rng=np.random.default_rng(7090449)
def noise(n):
    return rng.normal(size=n)+1j*rng.normal(size=n)
def star(A): return A.conj().T
def pt(A): return A.reshape(3,3,3,3).transpose(0,3,2,1).reshape(9,9)
def outer(z): return np.outer(z,z.conj())
signs=np.array([np.kron(u,u) for u in product([-1,1],repeat=3)])
mask = mm(signs.T, signs) / len(signs)
def tw(A): return mask*A
def phase(z): return z/abs(z) if abs(z)>0 else 1.
def antipodes(mod,z):
    assert abs(z)<=mod+1e-10
    if mod<1e-14: return [(0.,1.)]
    a=min(1.,abs(z)/mod)
    return [(sign*mod*phase(z),(1+sign*a)/2) for sign in (-1,1)]
def lift(b,c):
    # Explicit complex product vector, averaged over all eight signs.
    assert np.allclose(abs(b),abs(c),rtol=0,atol=1e-11)
    x=np.sqrt(abs(c))*np.exp(.5j*(np.angle(b)+np.angle(c)))
    y=np.sqrt(abs(c))*np.exp(.5j*(np.angle(b)-np.angle(c)))
    return tw(outer(np.kron(x,y)))
def blocks(S):
    return S[central],pt(S)[central]
def comp(S):
    B,C=blocks(S)
    M=-np.maximum(abs(B),abs(C))
    np.fill_diagonal(M,B.diagonal().real)
    return M

def reconstruct(S):
    B,C=blocks(S)
    d=B.diagonal().real
    out=I*0.
    for k in range(3):
        i,j=[a for a in range(3) if a!=k]
        c=C[:,k]/sqrt(d[k])
        P=I*0.
        for (u,pu),(v,pv) in product(antipodes(abs(c[i]),B[i,k]/sqrt(d[k])),
                                     antipodes(abs(c[j]),B[j,k]/sqrt(d[k]))):
            b=c.copy()
            b[i],b[j]=u,v
            P+=pu*pv*lift(b,c)
        q=d-abs(c)**2
        r,s=[A[i,j]-A[i,k]*A[k,j]/d[k] for A in (B,C)]
        h=max(abs(r),abs(s))
        assert h*h<=q[i]*q[j]+1e-10
        if h>1e-14:
            for (u,pu),(v,pv) in product(antipodes(1,r/h),antipodes(1,s/h)):
                br,cr=np.zeros((2,3),complex)
                br[i]=cr[i]=sqrt(q[i])
                br[j],cr[j]=h*u.conjugate()/sqrt(q[i]),h*v.conjugate()/sqrt(q[i])
                P+=pu*pv*lift(br,cr)
        for l in range(3):
            a=4*l
            assert P[a,a].real <= d[l]+1e-10
            P[a,a]=d[l]
        assert norm(P[central]-B)<2e-10 and norm(pt(P)[central]-C)<2e-10
        out+=P/3
    slack=(S-out).diagonal().real
    assert min(slack)>=-1e-10
    error=norm(S-out-np.diag(slack))
    assert error<1e-10
    return error

def sample(d,v,a,theta,small=0):
    S=I*a
    S[central]=np.diag(np.full(3,d))
    for i,j in edges:
        p,q=3*i+j,3*j+i
        S[p,q]=v*np.exp(1j*(theta if (i,j)==(0,2) else 0))
        S[q,p]=S[p,q].conjugate()
        S[4*i,4*j]=small*np.exp(1j*(i-2*j+.1))
        S[4*j,4*i]=S[4*i,4*j].conjugate()
    return S

def signs_test():
    e=1/sqrt(2)
    S=sample(1,e,1+e,np.pi/4)
    assert eig(S)[0]>=1-1e-12 and eig(S)[-1]<=1+sqrt(2)+1e-12
    assert abs(eig(pt(S))[0])<1e-12 and eig(comp(S))[0]<-.41
    assert eig(pt(sample(1,e,1+e,np.pi/4+.001)))[0]<0
    errors=[reconstruct(S),reconstruct(I),reconstruct(sample(1,e,1+e,0.))]
    print("Singular PPT complex cycle: min comparison %.10f, reconstruction error %.3g" % (eig(comp(S))[0],errors[0]))
    # Force an unequal pair with |B|=|C|, zero edges and small residuals.
    tie=sample(1.2,.08,1.6,.23,.08)
    errors.append(reconstruct(tie))
    partial=I.copy()
    partial[1,1]=partial[3,3]=1.5
    partial[1,3]=partial[3,1]=.5
    errors.append(reconstruct(partial))
    # Using the third pivot alone would overspend entry 12 by a quarter.
    U=sample(1,e,1+e,0.)
    U[0,0]=U[4,4]=2.1
    U[1,1]=1.25
    U[3,3]=2
    U[1,3]=U[3,1]=-.5
    assert min(eig(U))>=1-1e-12 and max(eig(U))<=1+sqrt(2)+1e-12
    assert min(eig(pt(U)))>0
    V=pt(U)[central]
    cost=abs(V[0,2]*V[2,1])+abs(V[0,1]-V[0,2]*V[2,1])
    assert abs(cost-1.5)<1e-12 and cost>U[1,1].real
    errors.append(reconstruct(U))
    print("One-pivot negative control: 1.50 exceeds 1.25. Averaging restores the fit.")
    count=bad=0
    for n in range(900):
        d=rng.uniform(1.012,1.19,3)
        B=np.diag(d).astype(complex)
        for i,j in edges:
            B[i,j]=rng.uniform(.01,.44)*sqrt((d[i]-1)*(d[j]-1))*phase(noise(1)[0])
            B[j,i]=B[i,j].conjugate()
        S=I.copy()
        S[central]=B
        for i,j in edges:
            k,l=3*i+j,3*j+i
            h=rng.uniform(.45,.999)*e
            r=rng.uniform(-1,1)*(e**2-h**2)**.5
            S[k,k],S[l,l]=1+e+r,1+e-r
            S[k,l]=h*np.exp(1j*rng.uniform(-1.15,1.15))
            S[l,k]=S[k,l].conjugate()
        assert min(eig(S))>=1-1e-10 and max(eig(S))<=1+sqrt(2)+1e-10
        if eig(pt(S))[0]<0: continue
        errors.append(reconstruct(S))
        count+=1
        bad+=int(eig(comp(S))[0]<-1e-9)
    assert bad>100
    print("Random PPT exchange reconstructions %d, including %d failing comparison. Worst error %.3g"%(count,bad,max(errors)))
    counts=np.zeros(4,dtype=int)
    for _ in range(2000):
        Q=np.linalg.qr(noise((9,9)))[0]
        r=int(rng.integers(1,9))
        S = tw(I + mm(sqrt(2) * Q[:, :r], star(Q[:, :r])))
        B,C=blocks(S)
        n=sum(abs(B[i,j])>=abs(C[i,j]) for i,j in edges)
        if n:
            counts[n]+=1
            assert eig(comp(S))[0]>-1e-10
    assert min(counts[1:])>0
    print("Comparison, central selections 1 to 3:",counts[1:].tolist())

def moving():
    d,v=1.02,.64
    angle=np.arccos((3*d*v**2-d**3)/(2*v**3))
    W0=pt(sample(d,v,1.68,angle,.006))
    assert abs(eig(W0)[0])<1e-12
    worst=motion=0.
    for _ in range(150):
        Q=np.linalg.qr(noise((9,9)))[0]
        U = mm(Q * np.exp(1j * rng.uniform(-2.9e-06, 2.9e-06, 9)), star(Q))
        W = mm(mm(U, W0), star(U))
        Z=tw(W)
        eps=norm(W-Z)
        assert 0<eps<1e-5 and min(eig(pt(Z)))>=1 and max(eig(pt(Z)))<=7/3
        mu,V=np.linalg.eigh(Z)
        lam,T=np.linalg.eigh(W)
        assert abs(lam[0])<1e-11 and mu[0]<.001 and mu[1]>1/3
        x=V[:,0]
        ph=np.kron(np.diag([phase(z).conjugate() for z in x[::4]]),np.eye(3))
        w = mm(ph, T[:, 0])
        x = mm(ph, x)
        w *= phase(mm(x.conj(), w)).conjugate()
        W, Z = (mm(mm(ph, W), star(ph)), mm(mm(ph, Z), star(ph)))
        l=x[::4].real
        assert min(l)**2>1/10
        H = np.eye(3) + mm((w - x).reshape(3, 3), np.diag(1 / l))
        G=np.kron(H,np.eye(3))
        assert norm(mm(G, x) - w) < 1e-12
        F0=np.diag(np.sqrt(np.kron(l,l)))
        Finv=np.linalg.inv(F0)
        E = mm(mm(F0, mm(mm(star(G), W - lam[0] * I), G) - (Z - mu[0] * I)), F0)
        assert norm(E - mm(mm(K, E), K)) < 1e-11 and norm(E) < 79 * eps
        R = mm(mm(3 / 1250 * Finv, K), Finv)
        Z1=Z-mu[0]*I-R
        assert min(eig(Z1))>-1e-10
        z1=eig(pt(Z1))
        assert z1[0]>.967 and z1[-1]/z1[0]<1+sqrt(2)
        assert norm(mm(mm(mm(mm(F0, star(G)), W - lam[0] * I), G), F0) - mm(mm(F0, Z1), F0) - 3 / 1250 * K - E) < 1e-11
        worst=max(worst,norm(E)/eps)
        motion=max(motion,norm(w-x))
    assert motion>1e-7
    print("Moving zero eigenvector, 150 complex trials, max distance %.4g, max observed ratio %.4g (bound 79)"%(motion,worst))

def path():
    for _ in range(1000):
        z=noise(3)
        z/=norm(z)
        p=abs(z)**2
        if max(p)<1-49/3200:
            M=(1+t/2)*np.eye(3)+t*np.diag(p)-t/2*np.ones((3,3))
            assert min(eig(M))>.0057
    print("Path diagnostics OK")


def witness():
    upper=F(1280777,10**6)
    delta=F(9,100)
    p=(F(3,5),F(2,5),F(0))
    assert sum(upper/2/(1-delta+upper*(F(1,2)+a)) for a in p) < 1
    assert 2*upper**2/625 < (delta-F(17,1000))**2
    assert F(2,625)<F(57,1000)**2
    assert F(8,75)>(F(26,100)+F(57,1000))**2
    assert F(14,225)>(F(19,100)+F(57,1000))**2
    u=I[0]*sqrt(.6)+I[4]*sqrt(.4)
    F0=[(I[3*i+j]-I[3*j+i])/sqrt(2) for i,j in edges]
    P=outer(u)+sum(outer(v) for v in F0)
    perms=list(it.permutations(range(3)))
    count=0
    for h,theta in product([.0003,.0025,.04],[0.,1.2,3.]):
        v=sqrt(1-h*h)*F0[0]+h*np.exp(1j*theta)*I[8]
        Q=P-outer(F0[0])+outer(v)
        assert norm(mm(Q, Q) - Q) < 1e-11 and abs(norm(P - Q) - sqrt(2) * h) < 1e-11
        assert min(eig(pt(I+t*Q)))>.017
        for a,b in ((0,2),(1,3)):
            L=np.trace(Q.reshape(3,3,3,3),axis1=a,axis2=b)
            assert norm(L-np.diag([1.6-h*h/2,1.4-h*h/2,1+h*h]))<1e-12
        for perm in perms:
            idx=[3*i+perm[j] for i,j in product(range(3),repeat=2)]
            R=Q[np.ix_(idx,idx)]
            assert norm(R-tw(R))>h
            count+=1
    print("Strict example, exact orbit margins, tested relative orderings:",count)

if __name__=="__main__":
    scalar()
    witness()
    path()
    signs_test()
    moving()
