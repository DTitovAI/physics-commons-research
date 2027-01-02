"""Algebra checks of the small-sphere proof. All tensors use Cartesian indices."""
import itertools
import numpy as np

np.seterr(all="raise")
rng=np.random.default_rng(20270102)
eye=np.eye(3)
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
eps=np.array([[np.cross(u,v) for v in eye] for u in eye])
directions=np.vstack([eye,-eye,np.array(list(itertools.product((-1,1),repeat=3)))/np.sqrt(3)])
weights=np.array([2/30]*6+[3/40]*8)
# An exact rule through degree four by symmetry, E[n_1^4]=1/5, E[n_1^2 n_2^2]=1/15.
def e(spec,*args):
    return np.einsum(spec,*args,optimize=False)
def sigma(v):
    return e("...i,iab->...ab",v,pauli)
def prod(a,b):
    return e("...ij,...jk->...ik",a,b)
def square(a):
    return prod(a.conj().swapaxes(-1,-2),a)
def basis():
    a=np.array([[[1,0,0],[0,-1,0],[0,0,0]],[[0,0,0],[0,1,0],[0,0,-1]]])
    return np.concatenate([a,[np.outer(eye[i],eye[j])+np.outer(eye[j],eye[i]) for i,j in [(0,1),(0,2),(1,2)]]])
def grad_basis():
    # Use all symmetric gradients and take the kernel of the momentum map.
    b=np.stack([e("ij,k->ijk",np.outer(a,c)+np.outer(c,a),d)
                for a,c in itertools.combinations_with_replacement(eye,2) for d in eye])
    D=e("xijj->ix",b)-e("xjji->ix",b)
    assert np.linalg.matrix_rank(D)==3
    P=np.eye(18)-prod(D.T,prod(np.linalg.inv(prod(D,D.T)),D))
    return e("xy,yijk->xijk",P,b)
def avg(x):
    return e("n,n...->...",weights,x)

n=directions
pi=eye-e("ni,nj->nij",n,n)
gamma=sigma(n)
def check(A,L):
    B=e("aij,bji->ab",eps,L)
    assert np.allclose(B,B.T) and abs(np.trace(B))<1.e-10
    v=e("iik->k",L)
    assert np.allclose(v,e("ijj->i",L))
    W=sigma(B-1j*A)*.5
    U=e("nj,jik,kab->niab",n,eps,W)*.5
    D=e("iab,nibc->nac",pauli,U)
    source=-prod(gamma,D)
    # Differentiate -Gamma sigma_i U_i directly and apply the round boundary operator.
    dD=.5*e("iab,jik,kbc->jac",pauli,eps,W)
    derivative=-prod(pauli[None],D[:,None])-prod(gamma[:,None],dD[None])
    out=-prod(gamma,e("nij,iab,njbc->nac",pi,pauli,derivative))
    err=np.max(abs(out+3*source))
    err=max(err,np.max(abs(avg(source))))
    bulk=avg(square(U).sum(axis=1)-square(D))/5
    correction=avg(square(source))/3
    target=(np.eye(2)*(np.sum(A*A)+np.sum(B*B))-2*sigma(np.cross(A,B).sum(axis=0)))/90
    err=max(err,np.max(abs(bulk+correction-target)),np.max(abs(correction-5*bulk/3)))
    assert np.linalg.eigvalsh(target)[0]>-1.e-10
    N=e("ijk,nk->nij",L,n)
    A_t=prod(prod(pi,A),pi)
    A0=A_t-.5*e("nii,njk->njk",A_t,pi)
    N_t=prod(prod(pi,N),pi)
    det=.5*(e("nii->n",N_t)**2-e("nij,nij->n",N_t,N_t))
    jac=avg(e("ni,ij,nj->n",n,A,n)**2)/6
    slack=avg(e("nij,nij->n",A0,A0))/9-jac-(np.sum(L*L)-np.sum(v*v))/30-avg(det)
    err=max(err,abs(slack-(np.sum(A*A)/45+np.sum(B*B)/15)))
    an=e("ni,ij,nj->n",n,A,n)
    err=max(err,abs(avg((an-avg(an))**2)*2-4*np.sum(A*A)/15))
    div2=np.sum(L*L)-e("imj,jmi->",L,L)
    err=max(err,abs(div2-np.sum(B*B)))
    # Spin curvature from independent spatial and extrinsic parts.
    K=A/2.+B+np.eye(3)*.7
    ric=A-np.trace(K)*K+prod(K,K)
    dual=np.trace(ric)*np.eye(3)/2-ric
    KK=sigma(K)*.5
    curvature=.5j*e("ijk,kab->ijab",eps,sigma(dual))
    curvature+=prod(KK[:,None],KK[None])-prod(KK[None],KK[:,None])
    err=max(err,np.max(abs(curvature+.5j*e("ijk,kab->ijab",eps,sigma(A)))))
    assert err<5.e-11
    return err

# Singles and pairwise sums test all quadratic coefficients on the constrained space.
z=np.zeros((3,3,3))
a=np.zeros((3,3))
pairs=[(A,z) for A in basis()]+[(a,L) for L in grad_basis()]
maximum=0.
count=0
for (A,L),(C,J) in itertools.combinations_with_replacement(pairs,2):
    maximum=max(maximum,check(A+C,L+J))
    count+=1
for _ in range(200):
    A,L=e("x,xab->ab",rng.normal(size=5),basis()),e("x,xabc->abc",rng.normal(size=18),grad_basis())
    maximum=max(maximum,check(A,L))
    # Active rotation of the inputs and of the measured momentum.
    B=e("aij,bji->ab",eps,L)
    rot,tri=np.linalg.qr(rng.normal(size=(3,3)))
    rot[:,2]*=np.linalg.det(rot)
    A1=e("ai,bj,ij->ab",rot,rot,A)
    L1=e("ai,bj,ck,ijk->abc",rot,rot,rot,L)
    B1=e("aij,bji->ab",eps,L1)
    assert np.max(abs(B1-e("ai,bj,ij->ab",rot,rot,B)))<1.e-11
    vec=np.cross(A,B).sum(axis=0)
    assert np.max(abs(np.cross(A1,B1).sum(axis=0)-e("ij,j->i",rot,vec)))<1.e-11
    maximum=max(maximum,check(A1,L1))
assert count==276
print("polarized pairs",count,"random combinations",200,"frame rotations",200)
print("round complement eigenvalue -3, bulk plus correction, all momentum signs, radius excess below tolerance 5e-11")
print("PASS")
