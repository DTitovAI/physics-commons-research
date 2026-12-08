"""Finite checks for PC-5651. Only Python and NumPy. No data files."""
import itertools as it
import math
from fractions import Fraction as Q
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
rng = np.random.default_rng(5651)
def close(x, y):
    assert np.allclose(x, y, atol=3e-11, rtol=3e-11), (x, y)

def target(d):
    h = np.ones((d, d))
    h[d//2:, d//2:] = -1
    return h.ravel()

def passive(d, k, repeated):
    # Number-state amplitudes by direct permutation sums. No row ansatz.
    n = 2*d + k + 2
    z = rng.normal(size=(n,n)) + 1j*rng.normal(size=(n,n))
    U = np.linalg.qr(z)[0]
    extra = list(range(2*d,2*d+k))
    det = [2*d]*k if repeated else extra
    D = np.arange(d)
    rows = [D[:,None,None,None], d+D[None,:,None,None]] + det
    cols = [D[None,None,:,None], d+D[None,None,None,:]] + extra
    K = np.zeros((d,d,d,d), complex)
    for perm in it.permutations(range(k+2)):
        term = 1
        for i, j in enumerate(perm):
            term = term * U[rows[i], cols[j]]
        K += term
    if repeated:
        K /= np.sqrt(math.factorial(k))
    T = np.diag(target(d))
    A = K.reshape(d*d,d*d)
    den = np.vdot(A,A).real
    assert den > 1.e-14
    scalar = np.vdot(A,T)/den
    cap = 1 - (d-2)*max(d//2-k,0)/d**2
    fid = abs(np.vdot(T,A))**2/(d*d*den)
    assert fid <= cap+1.e-12
    close(np.linalg.norm(T-scalar*A)**2, d*d*(1-fid))
    if k >= d//2:
        return
    # Find U-perp in the proof and calculate a balanced basis numerically.
    L = np.linalg.svd(U[:d,extra],full_matrices=True)[0][:,k:]
    B = L[:d//2]
    E = np.linalg.eigh(B.conj().T @ B)[1]
    L = L @ E @ np.fft.fft(np.eye(d-k), norm="ortho")
    close(L.conj().T @ L, np.eye(d-k))
    close(L.conj().T @ U[:d,extra], 0)
    weights = np.sum(abs(L[:d//2])**2,axis=0)
    close(weights, weights.mean())
    assert np.minimum(weights,1-weights).sum() >= d//2-k-1.e-10
    for ell, w in zip(L.T,weights):
        b = ell.conj() @ U[:d,d:2*d]
        Y = np.linalg.svd(b[None,:],full_matrices=True)[2].conj().T[:,1:]
        close(b @ Y, 0)
        def row(M):
            return np.einsum('a,abij,jl->ibl',ell.conj(),M,Y).reshape(d,-1)
        R, S = row(K), row(T.reshape(K.shape))
        close(np.linalg.svd(R,compute_uv=False)[1:],0)
        tail = np.linalg.svd(S,compute_uv=False)[1:]**2
        assert tail.sum() >= (d-2)*min(w,1-w)-1.e-10
        assert np.linalg.norm(S-scalar*R)**2 >= tail.sum()-1.e-10

def primitives():
    # Exact arithmetic in Q(sqrt(2)) for the single-mode branch.
    def mul(a,b):
        x,y=a
        u,v=b
        return x*u+2*y*v, x*v+y*u
    def add(a,b):
        return tuple(x+y for x,y in zip(a,b))
    t,h,u2=(1,-1),(Q(1,2),0),(0,Q(1,2))
    a0,a1,a2=h, add(mul(t,h),u2), add(mul(mul(t,t),h),mul(t,(0,1)))
    assert (a0,a1,a2)==(h,h,(-Q(1,2),0))
    V=np.array([[1-np.sqrt(2),2**(-.25)],[2**(-.25),.5]])
    close(np.linalg.eigvalsh(V),[.5-np.sqrt(2),1])
    # Lift a single-particle transfer matrix to two bosonic modes.
    H=np.array([[1.,1.],[1.,-1.]])/np.sqrt(2.)
    Fock=[(0,0),(0,1),(1,1)]
    F=np.empty((3,3))
    for i,(a,b) in enumerate(Fock):
        for j,(x,y) in enumerate(Fock):
            F[i,j]=(H[a,x]*H[b,y]+H[a,y]*H[b,x])/np.sqrt((1+(a==b))*(1+(x==y)))
    close(F.T @ F, np.eye(3))
    close((F.T @ np.diag([-.25,.25,-.25]) @ F)[:,1],[0,-.25,0])
    plus=H[:,0]
    for d in (4,8,16):
        amps=[]
        for x,y in it.product(range(d),repeat=2):
            flag=plus.copy()
            for block,bit in enumerate([x,y]):
                for j in range(d//2,d):
                    flag = flag * np.array([1,(-1)**int(bit==j)]) / 4
                if block==0:
                    flag = H @ flag
            amps.append(plus @ flag)
        close(4.**d*np.array(amps),target(d)/np.sqrt(2))
        close(16.**d*np.mean(np.abs(amps)**2),.5)

def scores(q,a,v,x,y,theta):
    d=2**q
    b=1-a
    p=(4*a*a-2*v*a*b+b*b)/4
    r=(4*a*a-2*v*a*b*(1-2*x-x*x)+b*b)/(16*p)*((1+x)/2)**(2*q-2)
    f=(y*(10+6*np.cos(theta))/16+(1-y)/d)*(y+(1-y)/d)
    return p,r,f

def direct(q,a,v,x,y,theta):
    # Choi matrices on |i,i> via tag-resolved amplitudes and path pinching.
    d=2**q
    N=d*d
    signs=target(d)
    tag=np.zeros((N,2))
    tag[:,0]=a
    tag[signs<0,:]-=(1-a)*np.array([v,np.sqrt(1-v*v)])
    G=tag @ tag.T
    pix=np.arange(N)
    for j in range(2*q):
        bit=(pix>>j)&1
        G *= np.where(bit[:,None]==bit[None,:],1.,x)
    p=np.trace(G)/N
    fr=(signs @ G @ signs)/(N*N*p)
    phase=np.exp(1j*theta*((pix//d) >= 3*d//4))
    C=np.outer(phase,phase.conj())
    for path in [pix//d,pix%d]:
        C *= np.where(path[:,None]==path[None,:],1.,y)
    fc=C.mean()
    close([p,fr,fc],scores(q,a,v,x,y,theta))
    return C,fr,fc.real

def reversal():
    # Rational checks of the reported illustrative comparison.
    a=Q(1,3)
    b=1-a
    v,x,y=Q(98,100),Q(996,1000),Q(997,1000)
    p=(4*a*a-2*v*a*b+b*b)/4
    fr=(4*a*a-2*v*a*b*(1-2*x-x*x)+b*b)/(16*p)*((1+x)/2)**2
    mu=Q(96,100)
    l=(y+(1-y)/4)/4
    u=(y+(1-y)/4)**2
    w=(mu-l)/(u-l)
    low,high=mu**2,(1-w)*l*l+w*u*u
    assert low < fr*fr < high
    assert p*Q(91,100)**4 < Q(82,100)**2
    pars=(2,float(a),float(v),float(x),float(y))
    z=np.arccos(float(2*w-1))
    c=[direct(*pars,t) for t in (z,-z,0,np.pi)]
    w=float(w)
    close((c[0][0]+c[1][0])/2,w*c[2][0]+(1-w)*c[3][0])
    def moment(i,j,t):
        return (t*np.kron(c[i][0],c[i][0])+(1-t)*np.kron(c[j][0],c[j][0])).mean()
    close([moment(0,1,.5),c[0][1]**2,moment(2,3,w)],list(map(float,(low,fr**2,high))))
    print("Two blocks: %.10f < %.10f < %.10f" % (low, fr**2, high))

if __name__=="__main__":
    for d in (4,8):
        for k in (0,1,2,3):
            for run in range(5):
                passive(d,k,run%2==1)
    print("40 passive networks, resolved patterns, fidelity and nontrivial row bounds: OK")
    primitives()
    print("Exact NS amplitudes, two-photon interference and flag circuits d=4,8,16: OK")
    for q in (2,3,4):
        for run in range(16):
            direct(q,*rng.random(4),rng.uniform(-np.pi,np.pi))
        for v in (0,1):
            for x in (0,1):
                direct(q,1/3,v,x,x,np.pi)
    close(scores(2,1/3,1,1,1,0),[1/9,1,1])
    print("60 rail and packed Choi comparisons including endpoints: OK")
    reversal()
    print("Finite checks passed. General statements require the proof.")
