"""Numerical diagnostics for the graph estimates. Proof.md is analytic."""
import numpy as np
from numpy.linalg import norm, svd

rng = np.random.default_rng(91640)
I = np.eye(2)
C = np.array([[0., 0.], [1., 0.]])


def rnd(shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def chart(A,r):
    L=A[r:,:r]
    R=A[:r,r:]
    S=A[r:,r:]-L@R
    assert np.allclose(A[:r,:r],np.eye(r),rtol=0,atol=1.e-12)
    P=np.eye(r)+L.conj().T@L
    Q=np.eye(r)+R@R.conj().T
    return L,R,S,P,Q


def excess(A,r,a):
    s=svd(A,compute_uv=False)
    y=s/norm(s)
    return sum(y**(2*a))-r**(1-a),norm(y[r:]),s


def basis(kind):
    # full copies, the rectangular example, and independent bottom identity
    n=3 if kind==1 else 4
    W=np.zeros((4,4,n),complex)
    W[0,:2,:2]=I
    W[1,2:,:2]=I
    W[2,2:,:2]=C
    W[2,:2,2:]=C.T if n==4 else I[:,0:1]
    if n==4:
        W[3,:2,2:]=I
    if kind==2:
        W=np.concatenate([W,np.array([np.kron(np.diag([0.,1.]),I)])])
    return W[:3] if kind==1 else W


def order(a,b):
    return [i*b+j for i in range(2) for j in range(2)]+[
        i*b+j for i in range(a) for j in range(b) if i>=2 or j>=2]


def test(A,B,M):
    r=2
    L,R,S,P,Q=chart(A,r)
    H,T,U,V,W=chart(B,r)
    a,b=A.shape
    f,g=B.shape
    rows,cols=order(a,f),order(b,g)
    Z=(np.kron(A,B)+M)[np.ix_(rows,cols)]
    _,_,J,PZ,QZ=chart(Z,4)
    assert max(norm(S),norm(U))<=norm(J)+1.e-13
    assert np.allclose((PZ@np.kron(Q,W))@np.linalg.inv(np.kron(P@Q,V@W))
                       @(np.kron(P,V)@QZ),PZ@QZ,atol=1.e-11,rtol=0.)
    T4=M.reshape(a,f,b,g)
    n=0
    for j in range(2,f):
        for k in range(2):
            F=T4[:,j,:,k]
            D=F[2:,:2]
            assert norm(F[:2,:2])<1.e-14
            assert norm(F[:2,2:])<=norm(J)+1.e-13
            assert norm(F[2:,2:]-D@R)<=norm(J)+norm(S)*norm(H)+1.e-13
            for z in [1,-1,1j,-1j]:
                Snew=chart(A+z*F,r)[2]
                assert norm(Snew)<=norm(J)*(2+norm(H)+norm(L)+norm(D))+1.e-13
            n+=1
    for alpha in [0.53,0.7,0.91]:
        e,tail,_=excess(Z,4,alpha)
        assert e>=-5.e-13
        if tail>1.e-7:
            assert 0.03<e/tail**(2*alpha)<10
    return n


count=slices=0
for i in range(3):
    for j in range(3):
        X,Y=basis(i),basis(j)
        for t in (0.001,0.003,0.01):
            for it in range(20):
                A=X[0]+t*np.einsum('i,ijk->jk',rnd(len(X)-1),X[1:])
                B=Y[0]+t*np.einsum('i,ijk->jk',rnd(len(Y)-1),Y[1:])
                M=sum(t**(1+(it%3)/2)*rnd(1)[0]*np.kron(U,V) for U in X[1:] for V in Y[1:])
                for trans in (False,True):
                    if trans:
                        args=A.conj().T,B.conj().T,M.conj().T
                    else:
                        args=A,B,M
                    slices+=test(*args)
                    count+=1
# Exact-rank perturbations involving both copies on different tests.
for k in (1,3):
    X=basis(0)
    for y in [0.01,0.01j,-0.03+0.02j]:
        Z=np.kron(X[0],X[0])+y*np.kron(X[k],X[k])
        e,tail,_=excess(Z,4,0.75)
        assert abs(e)<1.e-12 and tail<1.e-12
# Singular rank change versus invalid compression on the partner from #16187.
X=basis(1)
for a in [0.52,0.75,0.9]:
    for t in [0.01,0.02,0.03]:
        A=X[0]+t*X[2]
        assert excess(A,2,a)[0]>0
        assert sum(svd(A[:,:2],compute_uv=False)**(2*a))<2*(norm(A)**2/2)**a
print(count,"joint tests including adjoints,",slices,"slices with four phase tests each.")
print("3 orders per joint test, 6 exact-rank checks, 9 failed-compression controls passed.")
