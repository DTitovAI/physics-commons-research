"""Verification examples, Python 3 + NumPy. Run with assertions enabled."""
import numpy as np
from fractions import Fraction as F
from itertools import product
from functools import reduce

id2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
def kron(*a):
    return reduce(np.kron,a)
def adj(a):
    return a.conj().T
def trace_norm(a):
    return np.linalg.svd(a,compute_uv=False).sum()
def ent(a):
    p=np.linalg.eigvalsh(a)
    assert min(p)>0
    return -np.dot(p,np.log(p))
def tr_left(a):
    return np.trace(a.reshape(2,len(a)//2,2,len(a)//2),axis1=0,axis2=2)
def tr_right(a):
    return np.trace(a.reshape(len(a)//2,2,len(a)//2,2),axis1=1,axis2=3)
def spin(n):
    j=np.arange(1,n)
    g=np.sqrt(j*(n-j))/n
    K=np.diag(g,1)+np.diag(g,-1)
    pair=(kron(X,X)+kron(Y,Y))/2
    H=sum(c*kron(np.eye(2**i),pair,np.eye(2**(n-i-2))) for i,c in enumerate(g))
    A=kron(X,np.eye(2**(n-1)))
    B=kron(np.eye(2**(n-1)),Z)
    a,U=np.linalg.eigh(H)
    b,V=np.linalg.eigh(K)
    def spectral(d):
        return (U*d)@adj(U)
    for beta in (1/4,1/32,1/(32*n)):
        state=spectral(np.exp(beta*a))
        rho=state/np.trace(state)
        S=ent(tr_left(rho))+ent(tr_right(rho))-ent(rho)-ent(tr_left(tr_right(rho)))
        C=(V*(1/(1+np.exp(-beta*b))))@adj(V)
        def cf(M):
            return ent(M)+ent(np.eye(len(M))-M)
        I=cf(C[1:,1:])+cf(C[:-1,:-1])-cf(C)-cf(C[1:-1,1:-1])
        assert abs(S-I)<2e-12 and -2e-12<=S<=16*n*beta**(2*n-2)+2e-12
        if beta==1/4:
            raw=S
        s=np.pi*n/(2*beta)
        R=spectral(np.exp(1j*s*(beta*a-np.log(np.exp(beta*a).sum()))))
        W=R@A@adj(R)
        signal=trace_norm((W@B-B@W)@rho)
        assert abs(signal-2)<2e-10
        assert trace_norm((A@B-B@A)@rho)<1e-13
        for P,c in ((A,3),(B,5)):
            assert np.linalg.norm(np.linalg.solve(rho,P@rho),2)<c
        if n<=4 and beta==1/32:
            # Exhaust all six-state frame coefficients and reconstruct.
            local=[(np.eye(2)+sg*Q) for sg in (-1,1) for Q in (X,Y,Z)]
            D=[(3*q-2*np.eye(2))/2 for q in local]
            t=np.zeros_like(state)
            for seq in product(range(6),repeat=n):
                w=np.trace(kron(*(D[i] for i in seq))@state)
                assert abs(w.imag)<1e-11 and w.real>2**(-n)
                t+=w*kron(*(local[i] for i in seq))
            assert np.max(abs(state-t/(6**n)))<2e-12
    print("N",n,"beta=1/4 direct CMI",("%.3g"%raw if raw>2e-12 else "below absolute tolerance"),
          "mirror %.7f"%signal,"positive frame checks",6**n if n<=4 else "skipped")

def power_test():
    rng=np.random.default_rng(48139)
    def basis(n):
        return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
    total=0
    for n in [3,8,31]:
        U,V=basis(n),basis(n)
        x=np.exp(np.linspace(-4,0,n))
        x/=x.sum()
        y=np.exp(np.linspace(-110,0,n))
        y/=y.sum()
        # Left basis for sigma and right for rho.
        a,b=y[:,None],x[None,:]
        overlap=adj(V)@U
        E=(b-a)*overlap
        for t in [-17,-1,0.1,5,201]:
            diff=b**(1j*t)-a**(1j*t)
            parts=np.sqrt(a*b)/(b-a)+np.sqrt(b)/(np.sqrt(a)+np.sqrt(b))
            actual=overlap*diff*b
            assert np.max(abs(parts*E*diff-actual))<1e-12
            assert trace_norm(actual)<=(abs(t)+4+np.log(max(x)/min(x)))*trace_norm(E)
            assert trace_norm(diff*E*np.sqrt(a*b)/(b-a))<=abs(t)*trace_norm(E)+1e-12
            total+=1
    print("mixed spectral basis power tests",total)


def exact(n):
    # Diagonal similarity rationalizes each bond. Compressions commute
    # with that same diagonal similarity. Y'=K(I-Y^2)/2, Y(0)=0.
    L=2*(n-1)
    eye=np.diag([F(1)]*n)
    K=eye*0
    for i in range(1,n):
        K[i-1,i],K[i,i-1]=F(i,n),F(n-i,n)
    Y={1:K*F(1,2)}
    for j in range(3,L,2):
        Y[j]=-(K@sum(Y[a]@Y[j-1-a] for a in range(1,j-1,2)))*F(1,2*j)
    def coeff(slice_):
        T={k:M[slice_,slice_] for k,M in Y.items()}
        P=T
        out=[F(0)]*(L+1)
        for m in range(2,L+1):
            P={j:sum(P[j-i]@T[i] for i in T if j-i in P) for j in range(m,L+1,2)}
            if m%2==0:
                for j,M in P.items():
                    out[j]-=np.trace(M)*F(1,m*(m-1))
        return np.array(out,dtype=object)
    c=coeff(slice(1,n))+coeff(slice(0,n-1))-coeff(slice(1,n-1))-coeff(slice(0,n))
    assert all(isinstance(v,F) for v in c)
    assert all(x==0 for x in c[:L]) and c[L]>0
    print("N",n,"exact zeros below",L,"first coefficient",c[L])

if __name__=='__main__':
    r=6*F(1,63)
    assert 3*r/(1-r)<F(1,2)
    print("coefficient recursion error <=",3*r/(1-r))
    power_test()
    for n in range(3,8):
        exact(n)
        spin(n)
    print("Floating checks only. Near zero, entropy subtraction loses relative accuracy.")
