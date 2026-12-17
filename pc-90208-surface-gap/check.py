"""Diagnostics for Sections 3–6. Run with Python 3 and NumPy, assertions on."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import numpy as np
from numpy.linalg import norm
from math import sqrt
P=np.array([[F(17,20),F(3,20)],[F(3,10),F(7,10)]],dtype=object)
lam=np.array([F(2,3),F(1,3)],dtype=object)
assert np.array_equal(lam@P,lam)
@lru_cache(None)
def tr(k):
    a=np.linalg.matrix_power(P,k)
    for i,j in product(range(2),repeat=2):
        assert a[i,j]==lam[j]+F(11,20)**k*(int(i==j)-lam[j])
    return a

# Physical letters (a,b) carry the tensor sqrt(P[a,b]) |a><b|.
# The normalized supported basis consists of Markov bridges.
I=np.eye(4)
def join(k,r):
    out=np.zeros((16,4))
    for a,b,c in product(range(2),repeat=3):
        out[4*(2*a+b)+2*b+c,2*a+c]=sqrt(tr(k)[a,b]*tr(r)[b,c]/tr(k+r)[a,c])
    assert norm(out.T@out-I)<1e-12
    return out
def action(k,l,polar):
    out=np.zeros((4,4,4,4,4,4))
    for a,i,t,d,x,y in product(range(2),repeat=6):
        w=tr(k)[t,y]*tr(l)[y,x]*tr(k)[x,i]/tr(2*k+l)[t,i]
        if not polar:
            v=(tr(2*k+l)[t,i]/lam[i])/((tr(k)[a,i]/lam[i])*(tr(k)[t,d]/lam[d]))
            w*=v
        out[2*x+i,2*t+y,2*y+x,2*a+d,2*a+i,2*t+d]=sqrt(w)
    return out.reshape(256,16)

def keep_inside(A):
    # New middle factors follow the left and precede the right block.
    a=A.reshape((4,)*6)
    return np.einsum('abijxy,cz,dw->acdbijxzwy',a,I,I).reshape(4096,256)
def pair(k):
    return np.kron(join(k,1),join(1,k))
def embed(A,S):
    return np.einsum('rx,xaz->raz',S,A.reshape(16,16,16)).reshape(4096,16)
def test(l):
    # All inputs are in the support for length 1 buffers. Compare
    # adjacent lengths on the supported domain first.
    diffs=[]
    for k in (1,2,3,7,13,31):
        S=pair(k)
        raw=keep_inside(action(k,l,False))@S
        target=embed(action(k+1,l,False),S)
        assert norm(raw-target)<1e-12
        old=keep_inside(action(k,l,True))@S
        new=embed(action(k+1,l,True),S)
        assert norm(new.T@new-np.eye(16))<1e-12
        diffs.append(norm(old-new,2))
    assert diffs[0]>.01 and diffs[-1]<1e-7
    print("insertion",l,"compatible raw maps, polar discrepancies",
          " ".join("%.5g"%t for t in diffs[:4]),"last below 1e-7")
    # Extend from k=1 to k=2 on the full input, using the polar
    # unitary on span(W,V) and identity on its orthogonal complement.
    S=pair(1)
    old=keep_inside(action(1,l,True))
    W=old@S
    V=embed(action(2,l,True),S)
    F0=np.linalg.qr(np.hstack([W,V]),mode='reduced')[0]
    v,w=F0.T@V,F0.T@W
    E=np.eye(v.shape[0])
    B=v@w.T+(E-v@v.T)@(E-w@w.T)
    x,s,y=np.linalg.svd(B,full_matrices=False)
    assert min(s)>.1
    U=old+F0@((x@y-E)@(F0.T@old))
    assert norm(U.T@U-np.eye(256))<1e-10 and norm(U@S-V)<1e-10
    # Full output order L1,L2,R1,R2,insert,aux. The two internal
    # nearest-neighbor parent tests vanish on V but need not on W.
    J=join(1,1)
    H=np.eye(16)-J@J.T
    for side in [0,1]:
        def residual(X):
            u=np.moveaxis(X.reshape(16,16,16,16),side,0).reshape(16,-1)
            return norm(H@u)
        assert residual(V)<1e-11 and residual(W)>.001
    for side in [0,1]:
        # R2 + inserted block, inserted block + L1.
        first,second=(3,4) if side==0 else (4,0)
        J=join(1,l) if side==0 else join(l,1)
        cols=np.moveaxis(V.reshape((4,)*6+(16,)),(first,second),(0,1)).reshape(16,-1)
        assert norm((np.eye(16)-J@J.T)@cols)<1e-11
    print("whole input isometry, prescribed action and both seam tests pass",
          "with moving-boundary negative control")

def telescope():
    # Exact coefficient count for every monotone p, testing all
    # single-jump rays on these windows, including very short sums.
    for n in range(8,257):
        lo=(n+1)//2
        hi=3*n//4
        for j in range(1,hi//3+1):
            start=max(lo,3*j)
            for u in range(hi+1):
                # count m with m-2j < u <= m
                count=max(0,min(hi,u+2*j-1)-max(start,u)+1)
                assert count<=2*j
    print("exact averaging counts pass for n=8..256")
if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable Python assertions.")
    for l in [1,7,57]:test(l)
    telescope()
