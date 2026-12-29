"""Finite-dimensional controls on the spin-area normalization, using NumPy."""
import numpy as np

rng=np.random.default_rng(14293)
I=np.eye(2,dtype=complex)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)


def adj(A):
    return A.conj().swapaxes(-1,-2)


def boost(z):
    t=np.linalg.norm(z,axis=-1)
    S=np.einsum('...k,kij->...ij',z,pauli)
    return np.cosh(t)[...,None,None]*I+np.sinh(t)[...,None,None]*S/t[...,None,None]


def root(A):
    val,U=np.linalg.eigh(A)
    assert min(val)>0
    return (U*val**(-.5))@adj(U)


def check(A,B):
    np.testing.assert_allclose(A,B,rtol=2e-10,atol=2e-10)


def mean(M,w):
    return np.einsum('l,lij->ij',w,M)


def trials():
    # Deliberate omission test. Opposite boosts, cosh(rapidity)=2, J=I.
    Z=np.arccosh(2.)/2
    U=boost(np.array([[0,0,Z],[0,0,-Z]]))
    G=mean(adj(U)@U, np.array([.5,.5]))
    V=root(G)
    raw=V@I@V
    check(raw,.5*I)
    check(raw/abs(np.linalg.det(U@V)).mean(),I)
    print('Omitting spin-area factor changes the opposite-boost test from 1 to 1/2.')
    count=0
    for n in [2,3,7,19]:
        for _ in range(64):
            w=rng.uniform(size=n)
            w=w/w.sum()
            U=boost(rng.normal(size=(n,3))*.48)
            G=mean(adj(U)@U,w)
            V=root(G)
            J=boost(rng.normal(size=3)*.3)
            P=U@V
            check(mean(adj(P)@P,w), I)
            d=w@abs(np.linalg.det(P))
            check(1/d,np.sqrt(np.linalg.det(G)))
            check(np.linalg.det(V@J@V)/d**2,np.linalg.det(J))
            # Change of spin frame on all columns, followed by orthonormalization.
            M=boost(rng.normal(size=3)*.27)
            W=root(adj(M)@G@M)
            L=np.linalg.inv(V)@M@W
            check(adj(L)@L,I)
            check(W@adj(M)@J@M@W,adj(L)@V@J@V@L)
            # Independent changes of the local Lorentz frames on a fixed pair.
            T=boost(rng.normal(size=(n,3))*.3)
            check(abs(np.linalg.det(T@P)),abs(np.linalg.det(P)))
            count+=1
    print('Mean observer, determinant and frame-change checks:',count)
    for theta in np.linspace(-4,4,81):
        for sigma in pauli:
            A=np.cosh(theta/2)*I
            B=-np.sinh(theta/2)*sigma
            val,b=np.cosh(theta),np.sinh(theta)
            # RD has signs + and - on the two terms.
            check(A-B-b*sigma@(A+B),val*(A+B))
            check((adj(A+B)@(A+B)+adj(A-B)@(A-B))/(2*val),I)
            check(abs(np.linalg.det((A+B)/np.sqrt(val))),1/val)
    print('Round eigenpair checks along three axes:',81*3)
    # Smooth sphere cap with a long positive-radius segment, measured from the pole.
    x=(np.arange(20000)+.5)/20000
    y=np.clip(4*x-3,0,1)
    with np.errstate(under='ignore'):
        a=np.exp(-1/np.maximum(y,1e-12))
        b=np.exp(-1/np.maximum(1-y,1e-12))
    h=a/(a+b)
    angle=x+(np.pi-x)*h
    r=np.cumsum(np.cos(angle))/len(x)
    assert r[-1] > np.sin(.75)-.25 and min(r)>0
    assert np.min(np.diff(angle))>=-2e-15
    print('Cap radius sampling at 20000 midpoints: positive. Rounded seam radius %.6f' % r[-1])
    print('The sampling does not certify strictness near a flat seam.')


if __name__=='__main__':
    trials()
