"""Independent finite tests of the transport sign, filter and scale estimates."""
import numpy as np
from itertools import combinations,product
from math import log,ceil,e
rng=np.random.default_rng(70372702)
I=np.eye(2)
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
def op(n,things):
    h=np.ones((1,1))
    for i in range(n):
        h=np.kron(h,things.get(i,I))
    return h

def proj(K):
    u=np.linalg.eigh(K)[1][:,0]
    return np.outer(u,u.conj())
def ent(V):
    sv=np.linalg.svd(V.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,4),
                     compute_uv=False)
    p=sv*sv
    return -np.dot(p,np.log(np.maximum(p,1e-300)))

n=4
for power in (2.,3.1,4.):
    H=-sum(op(n,{i:Z}) for i in range(n))
    A=np.zeros_like(H,dtype=complex)
    for i,j in combinations(range(n),2):
        for a,b in product((X,Y,Z),repeat=2):
            A+=0.052*rng.normal()*op(n,{i:a,j:b})/(j-i)**power
    assert np.linalg.norm(A,2)<1.
    for s in (0.2,0.55,0.8):
        K=H+s*A
        E,U=np.linalg.eigh(K)
        assert E[1]-E[0]>.6
        P=proj(K)
        diff=E[:,None]-E[None,:]
        # Off the ground-state block any Hermitian choice with this response works.
        resp=np.zeros_like(diff,dtype=complex)
        mask=abs(diff)>.6
        resp[mask]=-1j/diff[mask]
        G=U@(resp*(U.conj().T@A@U))@U.conj().T
        dP=-1j*(G@P-P@G)
        eps=1e-5
        D=(proj(K+eps*A)-proj(K-eps*A))/(2*eps)
        assert np.linalg.norm(dP-D)<2e-8 and np.linalg.norm(-dP-D)>1e-4
        v=U[:,0]
        vprime=-1j*G@v
        rate=(ent(v+eps*vprime)-ent(v-eps*vprime))/(2*eps)
        rate2=(ent(np.linalg.eigh(K+eps*A)[1][:,0])
               -ent(np.linalg.eigh(K-eps*A)[1][:,0]))/(2*eps)
        assert abs(rate-rate2)<1e-7
print("Ground projection and disconnected-cut entropy derivatives: 9 points, sign reversed control fails")

# Finite product analogue of the filter. For omega beyond the support
# integrate F against sin via F(t)=-1/2+integral_0^t g for t>0.
t=np.arange(0,250.001,.002)
a=np.array([.31,.14,.09,.06,.04,.03])
g=np.prod(np.sinc(np.outer(t,a)/np.pi)**2,axis=1)
g/=2*np.trapezoid(g,t)
F=np.r_[-.5,-.5+np.cumsum(.5*(g[1:]+g[:-1])*.002)]
for om in (1.5,2.5,5.,9.):
    assert om>2*sum(a)
    assert abs(2*np.trapezoid(F*np.sin(om*t),t)+1/om)<5e-6
print("Finite sinc filter beyond its support: 4 frequencies")

# Test the possible displacement count, allowing the starting residue to vary.
for dim in (1,2,3):
    for r in (1,2,4,8):
        for step in (np.arange(dim)-2, np.arange(dim)*3+1):
            res=np.array(list(product(range(r),repeat=dim)))
            offsets=(res[:,None,:]-res[None,:,:]).reshape(-1,dim)
            hops=np.unique(offsets,axis=0)+r*step
            assert len(hops)==(2*r-1)**dim
            assert abs(hops-r*step).max()<r
print("Cell offset count with variable residue: 24 tests")

# Log of the order-dependent gain in (9), with unit constant, computed
# parametrically in log(r) to avoid overflow. This is not a finite-size bound.
def gain(x,D,b,delta,weak):
    m=ceil(x)
    cost=(D+1)*(log(m+1)+(1+delta)*log(log(e+m+1)))
    loss=-(D+1)*log(x)-b*log(log(e+x)) if weak else 0.
    return cost+loss
for D in (1,2,3,6):
    b=D+2
    for weak in (True,False):
        a=[gain(10**k,D,b,.5/(D+1),weak) for k in (5,10,15)]
        assert (0>a[0]>a[1]>a[2]) if weak else (0<a[0]<a[1]<a[2])
print("Logarithmic scale balance: decay with weakening, growth at bare critical power")
