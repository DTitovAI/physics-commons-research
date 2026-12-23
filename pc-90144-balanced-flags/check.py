"""Finite checks. With --experiment [verify.py] run additional qutrit examples."""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
import sys


def roots(p, a):
    # Multiply prod_(v in F_p^a)(T+v.z) over the field, without using additivity.
    zero=(0,)*(a+1)
    terms={zero:1}
    for v in product(range(p),repeat=a):
        out=defaultdict(int)
        for ext,m in terms.items():
            for j,c in enumerate((1,)+v):
                if c:
                    x=list(ext)
                    x[j]+=1
                    out[tuple(x)]+=m*c
        terms={k:t%p for k,t in out.items() if t%p}
    powers=sorted({k[0] for k in terms})
    q=p**a
    assert powers==[p**i for i in range(a+1)]
    assert 2*(q-powers[-2])>q-1
    return powers


def basic():
    assert Q(39,40)>Q(19,20)**2 and Q(1,40)/(1+Q(19,20))==Q(1,78)
    assert Q(1,78)*(2+Q(1,78)) < Q(1,36)
    assert Q(2,16)<(1-Q(7,12))**2
    # q=d=3, squared distances of third roots are 0 or 3.
    a=[Q(3*((x!=0)+(y!=0)+(x!=y)),2) for x,y in product(range(3),repeat=2)
       if (x,y)!=(0,0)]
    assert len(a)==8 and min(a)==3
    assert min(a)*6/9==2
    print("qutrit squared singular lower bound",min(a)*6/9)
    print("sufficient eta 1/36, sufficient ||3J-I||_F 1/40")
    for p,a in [(2,2),(2,3),(2,4),(3,1),(3,2),(5,1),(7,1)]:
        print("group size",p**a,"powers",roots(p,a))
    print("finite checks passed")


def experiment():
    import numpy as np
    from scipy.optimize import least_squares
    from pathlib import Path
    from hashlib import sha256
    import runpy
    verify=None
    if len(sys.argv)>2:
        f=Path(sys.argv[2])
        h='bd33df49a462a4811c2896ab93fdb505127475925cbef5542c925178d23b0a8d'
        if sha256(f.read_bytes()).hexdigest()!=h:
            raise ValueError("different proposal script")
        verify=runpy.run_path(str(f))['check_strong_ra_decomposition']
    adj=lambda x:x.conj().T
    def ei(A):
        s,U=np.linalg.eigh(A)
        return (U*np.exp(1j*s)) @ adj(U)
    def ptr(T):
        return np.trace(T.reshape(3,3,3,3),axis1=1,axis2=3)
    def vec(T):
        return np.ascontiguousarray(T,dtype=np.complex128).reshape(-1).view(float)
    I=np.eye(3)
    w=np.exp(2j*np.pi/3)
    us=[np.roll(I,1,axis=0),np.diag([1,w,w**2]),I]
    vs=[sum(w**(b*t)*np.kron(A,I[:,t:t+1]) for t,A in enumerate(us))/np.sqrt(3)
        for b in range(3)]
    P=[v@adj(v) for v in vs]
    assert np.linalg.norm(sum(P)-np.eye(9))<1e-12
    assert all(np.linalg.norm(ptr(p)-I)<1e-12 for p in P)
    # Basis for u(9), including the full diagonal to simplify vectorization.
    off=[]
    for a in range(9):
        for b in range(a):
            T=np.zeros((9,9),complex)
            T[a,b]=1/np.sqrt(2)
            off.extend([T-adj(T),1j*(T+adj(T))])
    skew=off+[1j*z for z in np.eye(9).reshape(9,9,1)*np.eye(9)]
    def coords(A):
        return vec(np.stack([T-np.trace(T)*I/3 for T in A]))
    D=np.stack([coords([ptr(K@p-p@K) for p in P]) for K in skew],axis=1)
    sv=np.linalg.svd(D,compute_uv=False)
    assert len(skew)==81 and sum(sv>1e-9)==16 and abs(sv[15]**2-2)<1e-9
    R=np.linalg.pinv(D,rcond=1e-10)
    rng=np.random.default_rng(166)
    for j in range(4):
        H=rng.normal(size=(9,9))+1j*rng.normal(size=(9,9))
        H+=adj(H)
        H-=np.kron(ptr(H),I/3)
        J=(np.eye(9)+0.024*H/np.linalg.norm(H))/3
        s,A=np.linalg.eigh(3*J)
        assert min(s)>0 and np.linalg.norm(ptr(J)-I)<1e-12
        S=(A*np.sqrt(s)) @ adj(A)
        delta=np.linalg.norm(S-np.eye(9))
        assert delta*(2+delta)<1/36
        def parts(W):
            G=np.kron(I,W)
            T=adj(G)@S@G
            z=np.zeros(len(skew))
            for step in range(25):
                K=np.tensordot(z,np.array(skew),axes=1)
                U=ei(-1j*K)
                B=[T@U@p@adj(U)@T for p in P]
                f=coords([ptr(X) for X in B])
                if np.linalg.norm(f)<2e-13:
                    return [G@X@adj(G) for X in B]
                z=-R@(f-D@z)
            raise ArithmeticError("inner iteration")
        def residual(t):
            return np.array([np.trace(X).real-3 for X in parts(rotation(t))][:2])
        generators=[1j*T[:3,:3] for T in off[:6]]
        rotation=lambda t:ei(sum(u*g for u,g in zip(t,generators)))
        U=rotation(rng.normal(size=6))
        rotate=parts(U@us[1])
        before=parts(U)
        assert max(np.linalg.norm(rotate[i]-before[(i+1)%3]) for i in range(3))<1e-9
        # This root search illustrates, but does not supply, the topological step.
        opt=least_squares(residual,np.zeros(6),method="trf",
                          gtol=1e-14,ftol=1e-14,xtol=1e-14,max_nfev=200)
        B=parts(rotation(opt.x))
        assert np.linalg.norm(sum(B)/3-J)<1e-10
        assert max(np.linalg.norm(ptr(X)-I) for X in B)<1e-10
        assert all(np.linalg.matrix_rank(X,tol=1e-10)==3 for X in B)
        assert min(np.linalg.eigvalsh(X).min() for X in B)>-1e-10
        if verify:
            assert verify(J,B,3,3)[0]
            assert not verify(J,[J]*3,3,3)[0]
        print("sample",j+1,"rank 9 -> [3,3,3], errors below 1e-10")
    print("derivative, covariance and numerical decompositions passed")
    if verify:
        print("proposal verifier accepted 4 samples and rejected 4 rank controls")


if __name__=="__main__":
    assert __debug__
    basic()
    if len(sys.argv)>1 and sys.argv[1]=="--experiment":
        experiment()
