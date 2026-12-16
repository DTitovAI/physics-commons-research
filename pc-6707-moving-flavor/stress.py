"""Independent small matrix checks. Python 3 and NumPy, no dynamics library."""
from itertools import combinations
from functools import reduce
import numpy as np
rng=np.random.default_rng(47013)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye(2)
def prod(ms):
    return reduce(np.kron,ms)
def at(n,i,m):
    return prod([m if j==i else I for j in range(n)])
def swap(n,i,j):
    # Direct permutation independent of the Pauli convention.
    return np.eye(2**n).reshape((2,)*2*n).swapaxes(i,j).reshape(2**n,2**n)
def bloch(B):
    return np.array([np.trace(B@p).real for p in pauli])
def den(a):
    return (I+np.einsum('i,ixy->xy',a,pauli))/2
def comm(H,X):
    return -1j*(H@X-X@H)
def tr(X,n,i):
    return np.trace(X.reshape((2,)*2*n),axis1=i,axis2=n+i).reshape((2**(n-1),)*2)
def same(x,y):
    assert np.max(np.abs(x-y))<2e-11

def curvature(n,missing):
    S=rng.normal(size=(n,3))
    S/=np.linalg.norm(S,axis=1)[:,None]
    X=prod([den(x) for x in S])
    J=rng.uniform(.04,.4,size=(n,n))
    J=(J+J.T)/2
    np.fill_diagonal(J,0)
    pairs=list(combinations(range(n),2))
    H=sum(J[i,j]*swap(n,i,j) for i,j in pairs)
    Hdot=sum((.3*i-.05*j)*swap(n,i,j) for i,j in pairs)
    Jdot=np.zeros_like(J)
    for i,j in pairs:
        Jdot[i,j]=Jdot[j,i]=.3*i-.05*j
    x1=comm(H,X)
    x2=(comm(H,x1)+comm(Hdot,X))/2
    mf1=np.cross(J@S,S)
    mf2=(np.cross(J@mf1+Jdot@S,S)+np.cross(J@S,mf1))/2
    defect=np.zeros_like(S)
    for i,j in pairs:
        d=J[i,j]**2*(1-S[i]@S[j])*(S[j]-S[i])/2
        defect[i]+=d
        defect[j]-=d
    for i in range(n):
        def one(x):
            return np.array([np.trace(at(n,i,p)@x).real for p in pauli])
        same(one(x1),mf1[i])
        same(one(x2)-mf2[i],defect[i])
        missing.append(float(np.linalg.norm(one(x2)-mf2[i])))
    same(defect.sum(axis=0),np.zeros(3))

def exterior(k):
    # Independent dense matrix expansion of the exterior term in (10).
    # Response insertions can occupy a spectator, either endpoint or a pair.
    N=k+1
    b=[den(rng.normal(size=3)*.1) for _ in range(N)]
    U=[den(rng.normal(size=3))-I/2 for _ in range(N)]
    G={}
    for i,j in combinations(range(N),2):
        G[i,j]=sum(rng.normal()*np.kron(x,y) for x in pauli for y in pauli)
    def place(n,slots,m):
        rest=[i for i in range(n) if i not in slots]
        order=list(slots)+rest
        x=prod([m]+[b[i] for i in rest])
        perm=[order.index(j) for j in range(n)]
        return x.reshape((2,)*2*n).transpose(perm+[u+n for u in perm]).reshape(x.shape)
    AN=sum(place(N,[i],U[i]) for i in range(N))
    AN+=sum(place(N,[i,j],m) for (i,j),m in G.items())
    h=swap(2,0,1)
    def K(m):
        return tr(comm(h,m),2,1)
    for i in range(k):
        obs=tr(comm(swap(N,i,k),AN),N,k)
        B=K(np.kron(b[i],b[k]))
        D=K(np.kron(b[i],U[k])+np.kron(U[i],b[k])+G[i,k])
        base=place(k,[i],D)
        for j in range(k):
            if j==i:continue
            base+=place(k,[i,j],np.kron(B,U[j]))
            M=G[min(i,j),max(i,j)]
            if i>j:M=h@M@h
            YY=np.kron(M,b[k])+np.kron(b[i],G[j,k])
            base+=place(k,[i,j],tr(comm(swap(3,0,2),YY),3,2))
        for j,r in combinations(range(k),2):
            if i!=j and i!=r:
                base+=place(k,[i,j,r],np.kron(B,G[j,r]))
        same(obs,base)
        R=comm(h,np.kron(b[i],b[k]))-np.kron(B,b[k])-np.kron(b[i],K(np.kron(b[k],b[i])))
        same(tr(R,2,1),0)
        same(tr(R,2,0),0)

bad=[]
for n in [2,3,4,5]:
    for _ in range(4):curvature(n,bad)
assert max(bad)>.01
print("exact one-body derivatives for 16 spin samples agree, omission of repeated bonds detected")
for k in [1,2,3,4]:
    exterior(k)
print("10 exterior expansions at levels 1 to 4 agree with the full partial trace")

# Angular splitting control. At the reference verify the unstable mode in
# the full complex transverse linearization, then perturb all eight packets.
for r in [1,2,5]:
    signs=np.repeat([1.,-1.],4*r)
    v=np.array([[x,y,z] for z in [.6,-.6] for x,y in ((.8,0),(0,.8),(-.8,0),(0,-.8)) for _ in range(r)])
    for delta in [0.,.001,.01]:
        z=v+delta*rng.normal(size=v.shape)
        z/=np.linalg.norm(z,axis=1)[:,None]
        A=(1-z@z.T)/len(z)
        H=1j*(np.diag(z[:,2]+A@signs)-.75*signs[:,None]*A)
        growth=np.linalg.eigvals(H).real.max()
        assert growth>.45
        if delta==0:assert abs(growth-.51)<2e-12
print("9 angular linearization tests passed (perturbations are samples)")
