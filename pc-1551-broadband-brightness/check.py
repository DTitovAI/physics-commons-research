"""Independent finite diagnostics, not a proof. Run with Python 3 and NumPy."""
from itertools import combinations_with_replacement, product
from fractions import Fraction as F
from math import pi, sin, cos, sqrt
import numpy as np

adj = lambda a: a.conj().T
norm = lambda a: np.linalg.norm(a, 2)
tn = lambda a: float(abs(np.linalg.eigvalsh((a + adj(a))/2)).sum())
eig = lambda a: np.linalg.eigvalsh(a)[::-1]
tol = 3e-10
rng = np.random.default_rng(1551)

def exact_grid():
    """All integer partitions in the box, no reliance on the clipping rule."""
    triples = [v[::-1] for v in combinations_with_replacement(range(7), 3)]
    masks = list(product((0,1), repeat=3))
    tested = 0
    for s in triples:
        ys = {}
        for y in triples:
            if all(v<=c for v,c in zip(y,s)):
                ys.setdefault(sum(y), []).append(y)
        for b in triples:
            P = sum(b)
            if not P or P>sum(s):
                continue
            optimum = min(sum(abs(u-v) for u,v in zip(y,b)) for y in ys[P])
            deficit = sum(max(0,u-v) for u,v in zip(b,s))
            assert optimum == 2*deficit
            for e in (F(0),F(1,5),F(2,3)):
                bound = F(sum(s))
                for mask in masks:
                    q = F(sum(u*m for u,m in zip(b,mask)), P)
                    if q>e:
                        cap = sum(c*m for c,m in zip(s,mask))
                        bound = min(bound,cap/(q-e))
                def allowed(x):
                    return sum(max(0, x*u/P-c) for u,c in zip(b,s)) <= x*e and x<=sum(s)
                assert allowed(bound) and not allowed(bound+F(1,1000))
            tested += 1
    s,b=np.array([6,2,2]),np.array([4,3,3])
    assert (np.cumsum(b)<=np.cumsum(s)).all() and np.maximum(b-s,0).sum()==2
    print("exact triples and three inverse tolerances:",tested)

def ordered(H):
    a,U = np.linalg.eigh(H)
    return np.maximum(a[::-1],0.), U[:,::-1]

def fill(s,b):
    lo,hi=0.,s.max()
    for _ in range(64):
        mid=(lo+hi)/2
        if np.minimum(s,b+mid).sum() < b.sum(): lo=mid
        else: hi=mid
    return np.minimum(s,b+hi)

def lift(U,V):
    """Unitary fractional powers with a cut through a largest gap."""
    Z=V@adj(U)
    # Diagonalize a Hermitian combination sharing the eigenvectors.
    w=np.exp(1j*0.391047)*Z
    _,W=np.linalg.eigh(w+adj(w))
    e=np.angle(np.diag(adj(W)@Z@W))
    a=np.sort(e)
    gap=np.diff(np.r_[a,a[0]+2*pi])
    k=np.argmax(gap)
    cut=(a[k]+gap[k]/2)%(2*pi)-2*pi
    angles=(e-cut)%(2*pi)+cut
    assert np.ptp(angles)<=2*pi*(1-1/len(U))+tol
    def U_t(t): return (W*np.exp(1j*t*angles))@adj(W)@U
    assert norm(U_t(1)-V)<tol
    return U_t

def unitary(n):
    return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]

def rectangular():
    count=0
    for n,d in ((2,4),(5,3),(4,4)):
        for _ in range(50):
            U,V=unitary(n),unitary(d)
            s0=np.sort(rng.random(n))[::-1]
            if count%3==0: s0[-1]=0.
            s=np.r_[s0,np.zeros(d)][:d]
            b=np.sort(rng.random(d))[::-1]
            b*=rng.random()*s.sum()/b.sum()
            r=fill(s,b)
            a=np.sqrt(np.divide(r,s,where=s>0,out=np.zeros(d)))
            k=min(n,d)
            T=(V[:,:k]*a[:k])@adj(U[:,:k])
            S=(U*s0)@adj(U)
            Y=T@S@adj(T)
            B=(V*b)@adj(V)
            assert norm(T)<=1+tol and abs(np.trace(Y)-b.sum())<tol
            assert abs(tn(B-Y)/2-np.maximum(b-s,0).sum())<tol
            count+=1
    print("rectangular, complex and missing-mode tests:",count)

def splitter(N,theta):
    j=np.arange(N+1)
    a=np.sqrt(2/(N+1))*np.sin(pi*(j+1)/(N+1))
    a[-1]=0
    launch=np.exp(1j*j*theta)*a
    b=np.fft.fft(launch,norm="ortho")
    weights=abs(b)**2
    x=np.angle(np.exp(1j*(theta-2*pi*j/(N+1))))
    assert abs(weights.sum()-1)<tol
    assert abs(weights@np.cos(x)-cos(pi/(N+1)))<tol
    assert weights@abs(x)<=pi**2/(2*(N+1))+tol
    return a,b

def rotate(t):
    c,s=cos(t),sin(t)
    return np.array([[c,-s,0.],[s,c,0.],[0.,0.,1.]])

def pair(x):
    # Unequal input caps exchange order and vanish at the band edges.
    s=np.array([1+sin(x),1-sin(x),.3])
    V=rotate(1.2*x)@np.diag(np.exp(1j*np.array([x,-x,0.])))@rotate(.4*x)
    b=np.array([.69+.25*sin(2*x),.69-.25*sin(2*x),.32])
    return np.diag(s),(V*b)@adj(V)

def settings(N):
    j=np.arange(N+1)
    z=(2*pi*j/(N+1)+pi/2)%(2*pi)-pi/2
    def gains(x,q):
        s=np.array([6+.5*sin(x),3,2,1-.5*sin(x)])
        return np.sqrt(2*q/s)
    for q in (np.full(4,.25),np.array([1.,0,0,0]),np.array([.6,.25,.1,.05])):
        V=unitary(4)
        Q=(V*q)@adj(V)
        bins=[]
        for x in z:
            if x<=pi/2: a=gains(x,q)
            else:
                t=(x-pi/2)/pi
                a=(1-t)*gains(pi/2,q)+t*gains(-pi/2,q)
            bins.append(a)
        bins=np.array(bins)
        for x in np.linspace(-pi/2,pi/2,55):
            _,b=splitter(N,x)
            T=V*(abs(b)**2@bins)
            S=np.diag([6+.5*sin(x),3,2,1-.5*sin(x)])
            Y=T@S@adj(T)
            p=np.trace(Y).real
            assert norm(T)<1+tol
            assert abs(p-2)<=6*pi*pi/(N+1) and tn(Y/p-Q)/2<=3*pi*pi/(N+1)
    assert 2-6*pi*pi/(N+1)>1.9927 and 3*pi*pi/(N+1)<.00362
    print("three settings on 55 frequencies passed the 8192-tap bounds")

def band(M,N):
    mesh=np.linspace(-pi/2,pi/2,M+1)
    nodes=[]
    for x in mesh:
        S,B=pair(x)
        s,U=ordered(S)
        b,V=ordered(B)
        r=fill(s,b)
        a=np.sqrt(np.divide(r,s,out=np.zeros_like(r),where=s>0))
        U=U*np.exp(2j*pi*rng.random(3))
        V=V*np.exp(2j*pi*rng.random(3))
        nodes.append((U,V,a))
    cells=[]
    for (U,V,a),(W,Z,c) in zip(nodes,nodes[1:]):
        cells.append((lift(U,W),lift(V,Z),a,c))
    def Th(x):
        x=(x+pi/2)%(2*pi)-pi/2
        if x>pi/2:
            t=(x-pi/2)/pi
            return (1-t)*Th(pi/2)+t*Th(-pi/2)
        p=(x+pi/2)*M/pi
        i=min(M-1,int(p))
        t=p-i
        u,v,a,c=cells[i]
        return (v(t)*((1-t)*a+t*c))@adj(u(t))
    bins=np.array([Th(2*pi*k/(N+1)) for k in range(N+1)])
    mismatch=excess=0.
    for x in np.linspace(-pi/2,pi/2,181):
        S,B=pair(x)
        a,b=splitter(N,x)
        # Explicitly propagate basis columns through all bins and return paths.
        paths=np.fft.ifft(b[:,None,None]*bins,axis=0,norm="ortho")[:N]
        returned=a[:N]*np.exp(1j*np.arange(N-1,-1,-1)*x)
        T=np.einsum("i,ijk->jk",returned,paths)*np.exp(-1j*(N-1)*x)
        direct=np.einsum("i,ijk->jk",abs(b)**2,bins)
        assert norm(T-direct)<tol and norm(T)<1+tol
        Y=T@S@adj(T)
        P=np.trace(B).real
        err=tn(Y-B)/2-np.maximum(eig(B)-eig(S),0.).sum()
        mismatch=max(mismatch,abs(np.trace(Y)-P))
        excess=max(excess,err)
    print("cells %d active %d max |power error| %.6f max positive absolute excess %.6f" %
           (M,N,mismatch,excess))
    return max(mismatch,excess)

if __name__=="__main__":
    exact_grid()
    rectangular()
    for N in (1,2,3,4,17,100):
        for x in np.linspace(-pi,pi,29):
            splitter(N,x)
    # Without the guard a two-port splitter at zero phase has moment 1, not 1/2.
    assert abs(np.fft.fft([1/sqrt(2)]*2,norm="ortho")[0])**2>.99
    assert abs(cos(pi/3)-.5)<tol
    # The midpoint between two optimal scalar transfers can give zero power.
    assert abs((1+(-1))/2)**2==0
    for x in np.linspace(-pi/2,pi/2,401):
        s=np.array([6+.5*sin(x),3,2,1-.5*sin(x)])
        assert min(s*np.arange(1,5))>=2-tol
        assert abs(s.sum()-12)<tol and s[0]>=5.5
    assert 4*s[-1]==2
    settings(8192)
    for M,N in ((12,256),(36,2048),(108,8192)):
        e=band(M,N)
    assert e<.12
    print("finite checks passed")
