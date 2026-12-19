"""Small-matrix tests for a cut of a noncommuting, oriented spin chain."""
from functools import reduce
import numpy as np

def tensor(*args):
    return reduce(np.kron,args)

def dag(x):
    return x.conj().T

def root(x):
    w,b=np.linalg.eigh(x)
    assert w.min()>0
    return (b*np.sqrt(w)) @ dag(b)

def heat(H,beta):
    w,b=np.linalg.eigh(H)
    p=np.exp(-beta*(w-w.min()))
    return (b*(p/p.sum())) @ dag(b)

def motion(H,t):
    w,b=np.linalg.eigh(H)
    return (b*np.exp(-1j*t*w)) @ dag(b)

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
def site(n,x,i):
    return tensor(np.eye(2**i),x,np.eye(2**(n-i-1)))

def ham(n):
    h=sum(site(n,.67*Z+.31*X,i) for i in range(n))
    for i in range(n-1):
        h+=site(n,X,i) @ site(n,X,i+1)+.49*site(n,Z,i) @ site(n,Y,i+1)
    return h

def gap(n,beta):
    # Right-norm Dirichlet quotient over all operators mod scalars.
    d=2**n
    g=tensor(np.eye(d),heat(ham(n),beta).T)
    e=np.zeros_like(g)
    for i in range(n):
        for p in (X,Y,Z):
            q=site(n,p,i)
            ad=tensor(q,np.eye(d))-tensor(np.eye(d),q.T)
            e+=dag(ad) @ g @ ad
    r=np.linalg.inv(root(g))
    a=np.linalg.eigvalsh(r @ e @ r)
    assert abs(a[0])<1.e-8 and a[1]>0
    if beta==0:
        assert abs(a[1]-8)<1.e-9
    return a[1]

def swap_a():
    # Two copies, exchange their first qubits.
    labels=np.arange(256).reshape(2,8,2,8)
    return np.eye(256)[labels.transpose(2,1,0,3).ravel()]

def regroup(f):
    # L1 R1 L2 R2 <-> L1 L2 R1 R2 in both row and column.
    return f.reshape([4]*8).transpose(0,2,1,3,4,6,5,7).reshape(256,256)

def project(f,tau):
    z=regroup(f).reshape(16,16,16,16)
    m=np.einsum('aibj,ji->ab',z,tensor(tau,tau))
    assert np.linalg.norm(m,2)<1+1.e-10
    return regroup(tensor(m,np.eye(16)))

def short_marginal(x):
    v=x.reshape(2,8,16).transpose(0,2,1).reshape(32,8)
    return v @ dag(v)

def recovered(b,v):
    # Rows are physical windows P1 P2. Columns index untouched references X1 X2.
    u=tensor(np.eye(16),dag(v)) @ b
    z=u.reshape(16,2,8,16,16).transpose(1,3,0,2,4).reshape(32,-1)
    return z @ dag(z)

def trnorm(x):
    return abs(np.linalg.eigvalsh(x)).sum()

def experiment(beta,t):
    h,h2=ham(4),ham(2)
    U=motion(h,t)
    u=motion(h2,t)
    U0=tensor(u,u)
    V=dag(U0) @ U
    tau=heat(h2,beta)
    rho=heat(h,beta)
    s=root(rho)
    b=tensor(s,s)
    out=tensor(V,V) @ b
    S=swap_a()
    W=tensor(U,U) @ S @ dag(tensor(U,U))
    Wn=tensor(V,V) @ S @ dag(tensor(V,V))
    M=project(Wn,tau)
    PiW=project(W,tau)
    rot=tensor(U0,U0)
    assert np.linalg.norm(dag(rot) @ PiW @ rot-M)<1.e-10
    delta=np.linalg.norm((Wn-M) @ out)
    assert abs(delta-np.linalg.norm((W-PiW) @ b))<1.e-10
    target=short_marginal(s)
    ideal=recovered(Wn @ out,V)
    assert trnorm(ideal-target)<1.e-10
    success=recovered(M @ out,V)
    missing=1-np.trace(success).real
    assert -1.e-10<missing<=2*delta+1.e-10
    # Failure outputs a maximally mixed qubit while retaining reference X1.
    failure=target-success
    failref=np.trace(failure.reshape(2,16,2,16),axis1=0,axis2=2)
    assert np.linalg.eigvalsh(failref).min()>-1.e-10
    err=trnorm(success+tensor(I/2,failref)-target)
    assert err<=4*delta+1.e-10
    tail=0.
    for j in [2,3]:
        for p in (X,Y,Z):
            for q in (X,Y,Z):
                a=site(4,p,0)
                z=dag(U) @ site(4,q,j) @ U
                tail+=np.linalg.norm((a @ z-z @ a) @ s)**2
    # Two twirl bounds with constant 1/8 and the two-copy factor 2.
    if beta==0:
        assert delta**2<=tail/8+1.e-10
    if t==0:
        assert max(delta,err,abs(missing),tail)<1.e-10
    print(f"{beta:3.1f} {t:4.2f} {tail:10.6f} {delta:10.6f} {max(0,missing):10.6f} {err:10.6f}")

if __name__=='__main__':
    for beta in [0.,.7,1.6]:
        print("beta",beta,"commutator gaps n=2,3,4:",*[f"{gap(n,beta):.6f}" for n in (2,3,4)])
    print("beta t    tail       delta       failure   trace_error")
    for beta in [0.,.7,1.6]:
        for t in [0.,.15,.4,.8]:
            experiment(beta,t)
    print("Projection covariance, norm rotation, exact ideal recovery and channel bounds passed.")
