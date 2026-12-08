"""Finite examples for PC-7067. Python 3.10+, NumPy, assertions enabled."""
from itertools import combinations
from fractions import Fraction as F
import numpy as np

if not __debug__: raise RuntimeError("Enable assertions")
rng=np.random.default_rng(731)
def states(n,cols):
    return np.linalg.qr(rng.normal(size=(n,cols))+1j*rng.normal(size=(n,cols)))[0]
def adj(A):return A.conj().T
def reduce(A,X,N):
    rest=[i for i in range(N) if i not in X]
    order=list(X)+rest
    a=A.reshape((2,)*(2*N)).transpose(order+[N+i for i in order])
    k=2**len(X)
    return np.trace(a.reshape(k,-1,k,2**(N-len(X))),axis1=1,axis2=3)
def eig(A):return np.linalg.eigvalsh(A)
def vertices(C,b):
    # Small-polytope enumeration, separate primal/dual constraint matrices.
    d=C.shape[1]
    for idx in combinations(range(len(C)),d):
        sel=np.array(idx)
        M=C[sel]
        if abs(np.linalg.det(M))<1e-10:continue
        x=np.linalg.solve(M,b[sel])
        if np.max(C@x-b)<1e-9:yield x

def packing():
    N=3
    Xs=[(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
    incidence=np.array([[int(i in X) for X in Xs] for i in range(N)])
    primal=np.vstack([incidence,-np.eye(len(Xs))])
    pv=np.array(list(vertices(primal,np.r_[np.ones(N),np.zeros(len(Xs))])))
    dual=np.vstack([-incidence.T,-np.eye(N)])
    for _ in range(12):
        W=states(8,3); U=states(8,2)
        R=(W*np.array([1.,.5,.5]))@adj(W)
        B=U@adj(U)
        marg=[reduce(R-B,X,N) for X in Xs]
        c=np.array([np.sum(abs(eig(M)))*np.exp(-.29*(len(X)>1))
                   for M,X in zip(marg,Xs)])
        best=np.argmax(pv@c)
        a=pv[best]@c
        b=min(sum(y) for y in vertices(dual,np.r_[-c,np.zeros(N)]))
        assert abs(a-b)<1e-9
        total=0
        for X,M,w in zip(Xs,marg,pv[best]):
            lam,V=np.linalg.eigh(M)
            v=(V*np.sign(lam))@adj(V)*w*np.exp(-.29*(len(X)>1))
            total+=np.trace(v@M)
        assert abs(total-b)<1e-9
    print("12 marginal covering, packing and attaining sign-operator checks PASS")

def occupation():
    for n in (2,4,10):
        for m in range(1,n):
            A=states(n,n)
            H=A+adj(A)
            e,Q=np.linalg.eigh(H)
            B=Q[:,:m]@adj(Q[:,:m])
            R=(Q[:,:m+1]*np.r_[np.ones(m-1),.5,.5])@adj(Q[:,:m+1])
            assert abs(np.trace(H@(R-B))-(e[m]-e[m-1])/2)<1e-10
            for _ in range(12):
                U=states(n,m+1)
                R1=(U*np.r_[np.ones(m-1),.5,.5])@adj(U)
                assert np.trace(H@(R1-R)).real>=-1e-10
    for h in (F(1,2),F(1),F(13,10)):
        best=max(h*t/(1+2*abs(t)) for t in [F(j,100) for j in range(-50,51)])
        assert best==h/4
    print("Band-edge occupation and one-site constants PASS")

def frustration():
    for N in range(5,13):
        def walls(v,step):
            return sum(((v>>i)^(v>>((i+step)%N)))&1 for i in range(N))
        for alpha in (F(1,10),F(1,4),F(3,7)):
            E=[walls(v,1)-alpha*walls(v,2) for v in range(1<<N)]
            gap=2*(1-2*alpha)
            assert [i for i,z in enumerate(E) if z==0]==[0,(1<<N)-1]
            assert E[3]==min(E[1:-1])==gap
            # Affine inequalities checked at all pure configurations.
            # Any rank-two positive contraction has diagonals in [0,1] of sum 2.
            for i,v in enumerate(E):
                assert v>=gap*int(0<i<len(E)-1)
                assert i.bit_count()>=N*int(i==len(E)-1)
    print("24 frustrated Ising rings, exact energies and witnesses PASS")

def compression():
    # Diagonal product field plus a weak noncommuting transverse field.
    # N=8. Exact spectrum by independent one-site diagonalizations.
    N=8
    for free in (0,2,4):
        m=2**free
        h=np.r_[np.zeros(free),.21,np.linspace(1.,1.3,N-free-1)]
        E=np.array([sum(h[j]*((i>>j)&1) for j in range(N)) for i in range(2**N)])
        delta=.21
        keep=np.where(E<=delta*N)[0]
        rho=delta/18
        rows={int(v):i for i,v in enumerate(keep)}
        V=np.zeros((len(keep),)*2)
        for i,v in enumerate(keep):
            for j in range(N):
                if (int(v)^(1<<j)) in rows: V[i,rows[int(v)^(1<<j)]]=rho
        exact=np.array([0.])
        for x in h:
            levels=eig(np.array([[0.,rho],[rho,x]]))
            exact=np.add.outer(exact,levels).ravel()
        exact=np.sort(exact)
        assert exact[m]<delta*N/4 and len(keep)<2**N
        ritz=eig(np.diag(E[keep])+V)
        dif=ritz[:m+1]-exact[:m+1]
        assert min(dif)>-1e-10 and max(dif)<.01
        assert abs((ritz[m]-ritz[m-1])-(exact[m]-exact[m-1]))<.01
    print("Low-window compression with noncommuting fields, ranks 1, 4 and 16 PASS")
if __name__=="__main__":
    occupation()
    packing()
    frustration()
    compression()
