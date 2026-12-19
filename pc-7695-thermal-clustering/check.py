"""Small noncommuting tests, distinct from a proof of the uniform bounds."""
import numpy as np
from functools import reduce

rng=np.random.default_rng(7695)
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
def kron(*a):return reduce(np.kron,a)
def spectral(H,f):
    d,u=np.linalg.eigh(H)
    return (u*f(d)) @ u.T.conj()
def normalize(m):return m/np.trace(m)
def real(x):
    assert abs(x.imag)<1e-9
    return float(x.real)
def tr(m):return real(np.trace(m))
def tn(m):return np.linalg.svd(m,compute_uv=False).sum()
def reduce_to(m,keep,n=6):
    rest=[i for i in range(n) if i not in keep]
    ix=keep+rest
    z=m.reshape([2]*(2*n)).transpose(ix+[i+n for i in ix])
    a,b=2**len(keep),2**len(rest)
    return np.trace(z.reshape(a,b,a,b),axis1=1,axis2=3)
def entropy(m):
    s=np.linalg.eigvalsh(m)
    assert s.min()>0
    return -sum(s*np.log(s))
def centered(m):
    return m-kron(reduce_to(m,[0,1],4),reduce_to(m,[2,3],4))
beta=2.1
def gibbs(h):return normalize(spectral(h,lambda d:np.exp(-beta*d)))
H0=np.zeros((64,64),complex)
V=np.zeros_like(H0)
def add(a,b,t):
    h=V if a<3<=b else H0
    h[:]+=kron(*([I]*a+[t]+[I]*(5-b)))
for i in range(6):
    add(i,i,.36*X+(.13+.04*i)*Z-.09*Y)
    for j in range(i+1,6):
        dist=j-i
        term=kron(Z,*([I]*(dist-1)),Z)+.17*kron(X,*([Y]*(dist-1)),X)
        add(i,j,-.62*np.exp(-.65*(dist-1))*term)
H=H0+V
assert np.linalg.norm(V @ H0-H0 @ V)>1
w=gibbs(H0)
rho=gibbs(H)
A=kron(Z,*([I]*5))
B=kron(*([I]*5),Z)
A0=A-tr(w @ A)*np.eye(64)
b0=tr(w @ B)
b=tr(rho @ B)
assert abs(b-b0)>1e-4

def propagate(steps):
    E=[np.eye(64,dtype=complex) for _ in range(3)]
    for k in range(steps):
        s=(k+.5)/steps
        d,U=np.linalg.eigh(H0+s*V)
        g=beta*(d[:,None]-d[None,:])/2
        factors=np.divide(np.tanh(g),g,out=np.ones_like(g),where=g!=0)
        W=U @ (factors*(U.T.conj() @ V @ U)) @ U.T.conj()
        for j in range(1,4):
            h=3-j
            D=reduce_to(W,list(range(h,6-h)))/4**h
            step=spectral(D,lambda v:np.exp(-beta*v/(2*steps)))
            E[j-1]=kron(np.eye(2**h),step,np.eye(2**h)) @ E[j-1]
    return E
def raw(E):return E @ w @ E.T.conj()
errors=[]
for steps in (8,16,32):
    E=propagate(steps)
    r=normalize(raw(E[-1]))
    err=tn(r-rho)
    errors.append(err)
    print('midpoints',steps,'Gibbs trace error %.5g'%err)
assert errors[-1]<.0002 and errors[-1]<errors[0]/12
# Telescope through radii 1 and 2, retain the true remainder from radius 3.
# Deliberately test the full mean vs the isolated mean.
z=tr(raw(E[-1]))
b=tr(r @ B)
target=tr(r @ A @ B)-tr(r @ A)*b
D=[raw(F) for F in E]
diffs=[D[0],D[1]-D[0],D[2]-D[1]]
rhs=sum(tr(x @ A0 @ (B-b*np.eye(64))) for x in diffs)/z
shift=sum(tr(x @ (B-b0*np.eye(64))) for x in diffs)/z
wrong=sum(tr(x @ A0 @ (B-b0*np.eye(64))) for x in diffs)/z
assert abs(rhs-target)<1e-11 and abs(shift-(b-b0))<1e-11
assert abs(wrong-target)>1e-6
print('covariance %.8g omitted-mean error %.5g'%(target,abs(wrong-target)))
# Trace comparison on two-site blocks. Inputs are exactly product at the cut.
left=reduce_to(w,[0,1,2])
leftprod=kron(reduce_to(w,[0,1]),reduce_to(w,[2]))
v=kron(leftprod,reduce_to(w,[3,4,5]))
F=E[0]
def out(incoming):return reduce_to(normalize(F @ incoming @ F.T.conj()),[0,1,4,5])
sig=out(w)
tau=out(v)
assert tn(centered(tau))<1e-11
assert tn(sig-tau)<=np.linalg.norm(F,2)**2*tn(left-leftprod)/tr(raw(F))+1e-11
assert tn(centered(sig))<=3*tn(sig-tau)+1e-12
whole=reduce_to(rho,[0,1,4,5])
mutual=entropy(reduce_to(rho,[0,1]))+entropy(reduce_to(rho,[4,5]))-entropy(whole)
assert mutual>0
print('two-site blocks trace defect %.7g mutual information %.7g nats'%(
      tn(centered(whole)),mutual))
# Independent check of order contraction for 5 consecutive cuts. Each block
# has two qubits. The incoming and outgoing legs have a correlated state.
def random_matrix():
    m=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    return m @ m.T.conj()
D=I
N=Z
lo,hi=-1.,1.
for _ in range(5):
    omega=normalize(random_matrix())
    F=random_matrix()
    F=.3*np.eye(4)+F/np.linalg.norm(F,2)
    def mean(M):return tr(omega @ kron(M,I))
    def T(M):
        a=kron(omega,I) @ kron(M,F)
        return reduce_to(a,[2],3)
    mid=mean(N)/mean(D)
    lo,hi=lo+.3/1.3*(mid-lo),hi-.3/1.3*(hi-mid)
    D,N=T(D),T(N)
    for G in (N-lo*D,hi*D-N):
        assert np.linalg.norm(G-G.T.conj())<1e-11
        assert np.linalg.eigvalsh(G).min()>-1e-11
assert abs(hi-lo-2*(1-.3/1.3)**5)<1e-12
print('relative order width after five steps %.8f'%(hi-lo))
