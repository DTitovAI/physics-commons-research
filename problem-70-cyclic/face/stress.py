"""Deterministic floating-point attempts at falsifying the algebra. No proof by sampling."""
import numpy as np
def mm(left,right):
    pattern={(1,1):"i,i->",(1,2):"i,ij->j",(2,1):"ij,j->i",(2,2):"ij,jk->ik"}
    return np.einsum(pattern[(left.ndim,right.ndim)],left,right,optimize=False)
from numpy.linalg import norm,eigvalsh,svd
from math import sqrt
rng=np.random.default_rng(770173)
def rand(m,n):return rng.standard_normal((m,n))+1j*rng.standard_normal((m,n))
def dag(x):return x.conj().T
def unit(n):return np.linalg.qr(rand(n,n))[0]
def op(x,y=None):return np.outer(x,x.conj() if y is None else y.conj())
def pt(x,p=3,q=3):return x.reshape(p,q,p,q).transpose(0,3,2,1).reshape(p*q,p*q)
def pa(x,p,q):return pt(x,p,q).T
def real(x):return np.r_[x.real.flatten(),x.imag.flatten()]
def vec(x):return x.reshape(-1)
def pos(x):
 assert norm(x-dag(x))<1e-10 and eigvalsh(x)[0]>-1e-10
def basis(n):return np.eye(n,dtype=complex)
def sym(i,j,k=1):return (basis(9)[3*i+j]+k*basis(9)[3*j+i])/sqrt(2)
t=(1+sqrt(17))/4
q=2*t-2
T=t+2e-6
I=basis(9)
V=np.stack([sym(0,1,-1),sym(0,2,-1),sym(1,2,-1),I[8]],axis=1)
U=np.stack([I[0],I[4],sym(0,1),sym(0,2),sym(1,2)],axis=1)
P0 = mm(V, dag(V))
A=np.diag(np.sqrt([1,1,q]))
B=np.kron(A,A)
e=vec(basis(3))/sqrt(3)
K=I-op(e)
def bvec(M): return mm(mm(mm(mm(K, B), pt(M)), B), e)
def weight(M): return mm(mm(mm(mm(e, B), pt(M)), B), e).real
def rotations():
 for i in range(3):
  for j in range(3):
   v=op(basis(3)[i],basis(3)[j])
   g=v-dag(v) if i<j else 1j*(v+dag(v))
   for z in (np.kron(g,basis(3)),np.kron(basis(3),g)):
    yield real(mm(mm(dag(U), z), V))
R=np.stack(list(rotations()),axis=1)
Urot,srot,_=svd(R,full_matrices=False)
Urot=Urot[:,srot>1e-15*srot[0]]
N = np.eye(40) - mm(Urot, Urot.T)
assert norm(mm(N, R)) < 1e-11
def rotate(J):
 # Find a true projector with the requested off-diagonal block.
 L,h,H=svd(J,full_matrices=False)
 phi=.5*np.arcsin(2*h)
 Z = mm(V, dag(H)) * np.cos(phi) + mm(U, L) * np.sin(phi)
 return mm(Z, dag(Z))
maxb=0
samples=[]
for _ in range(600):
 v = mm(N, rng.normal(size=40))
 J=(v[:20]+1j*v[20:]).reshape(5,4)
 J*=rng.uniform(.002,.125)/norm(J)
 P=rotate(J)
 D=P-P0
 M = mm(mm(U, J), dag(V))
 assert norm(mm(mm(I - P0, D), P0) - M) < 1e-11
 assert norm(mm(P, P) - P) < 1e-11
 for axes in ((0,2),(1,3)):
    z=np.trace(M.reshape(3,3,3,3),axis1=axes[0],axis2=axes[1])
    assert norm(z-dag(z))<1e-10
 b=bvec(M+dag(M))
 C = mm(mm(mm(M, V[:, 1]).reshape(3, 3), np.diag([0, 0, 1])), dag(V[:, 1].reshape(3, 3)))
 C += mm(mm(mm(M, V[:, 2]).reshape(3, 3), np.diag([0, 0, 1])), dag(V[:, 2].reshape(3, 3)))
 assert norm(sqrt(3)*b-vec((1-q)*(C-dag(C))))<1e-10
 a=weight(D)
 d=norm(D)
 assert .245*d*d/6<a<=d*d/3 and d<.18
 v=bvec(D)-b
 assert abs(np.vdot(v,b).real)<1e-12
 assert norm(b)**2/a<.091 and norm(v)**2/a<1.075*d*d
 maxb=max(maxb,norm(b)**2/a)
 samples.append(P)
J=np.zeros((5,4));J[3,3]=.01
anti = norm(bvec(mm(mm(U, J), dag(V)) + mm(mm(V, dag(J)), dag(U)))) ** 2 / weight(rotate(J) - P0)
assert anti>.7
print("600 stationary perturbations. Largest sampled linear ratio, nonstationary control",round(maxb,7),round(anti,7))

# Random complex rotations with a common angular deficit but arbitrary Schmidt frames.
for _ in range(500):
 h=.5+rng.uniform(-.01,.01,size=2)
 u=rng.uniform(0,.02)
 Z=unit(2)
 G=unit(2)
 a=np.sqrt(1-u)
 W0=np.array([[a,0,sqrt(u)],[0,1,0],[-sqrt(u),0,a]])
 def ext(J):
    R=basis(3)
    R[:2,:2]=J
    return R
 beta = mm(mm(ext(Z), W0), ext(G))
 base=basis(3)[2]
 w=beta[:,:2]*np.sqrt(h*(1-h))
 C=w[:2,:]
 M,sv,H=svd(C)
 J = mm(-M, H)
 E=unit(2)
 ang=rng.uniform(.069,1.55)
 U0 = mm(mm(E, np.diag(np.exp(1j * np.array([-ang, ang])))), dag(E))
 v = mm(mm(dag(J), E), np.array([[1, 1], [-1, 1]])) / sqrt(2)
 wBell = mm(np.array([[0, 1], [-1, 0]]), mm(U0, J).T) / sqrt(2)
 G=unit(2)
 d=rng.uniform(0,.01)
 r=(1-d*sqrt(2-d*d))/2
 V0 = mm(mm(mm(G, np.diag(np.sqrt([2 * r, 2 * (1 - r)]))), dag(G)), wBell)
 assert abs(norm(V0)-1)<1e-10 and abs(1-2*abs(np.linalg.det(V0))-d*d)<1e-10
 target=basis(4)+T*op(vec(V0))
 X=target.copy()
 W = basis(3) + mm(mm(T * beta, np.diag([1 - h[0], 1 - h[1], 1])), dag(beta))
 c=np.linalg.inv(W)[2,2].real
 k=T/2
 x=1-k+.0005
 D=1+.49*T
 cost=0
 mat=np.zeros((9,9),dtype=complex)
 for i in range(2):
    col=v[:,i]
    ci = mm(w, col)
    pi=ci[:2]/norm(ci[:2])
    pi3=np.r_[pi,0]
    X-=x*op(np.kron(col,pi))
    f=T*T*c*(norm(ci[:2])**2/x+abs(ci[2])**2/D)
    cost+=f
    M=np.block([[D*op(base)+x*op(pi3),T*op(base,ci)],[T*op(ci,base),f*W]])
    pos(M)
    pos(pa(M,2,3))
    L=np.kron(np.column_stack([np.r_[col,0],base]),basis(3))
    mat += mm(mm(L, M), dag(L))
 assert cost<1
 pos(X)
 pos(pa(X,2,2))
 ids=[0,1,3,4]
 mat[np.ix_(ids,ids)]+=X
 mat[6:,6:]+=(1-cost)*W
 mat[np.ix_([2,5],[2,5])]+=np.diag(1+T*h-D)
 P=np.zeros((9,9),dtype=complex)
 P[np.ix_(ids,ids)]=op(vec(V0))
 for i in range(2):
    P+=op(sqrt(h[i])*I[3*i+2]+sqrt(1-h[i])*np.kron(base,beta[:,i]))
 P+=op(np.kron(base,beta[:,2]))
 assert norm(mat-I-T*P)<1e-10
print("500 angular tests, both transposes, two row costs and full matrix reconstruction passed")

# Independently form both shifted face caps and eigenvalue identities in the actual frames.
count=0
for P in samples:
 g=rand(9,9)
 D=g+dag(g)
 Y=I+t*P+D*(.0001/norm(D))
 Y+=max(0,-eigvalsh(pt(Y))[0]+.00001)*I
 spec,A=np.linalg.eigh(Y)
 m,H=np.linalg.eigh(pt(Y))
 Q = mm(A[:, 5:], dag(A[:, 5:]))
 lam=m[0]
 d=norm(Y-I-t*Q)
 if lam+d>.0034:continue
 count+=1
 left,l,right=svd(H[:,0].reshape(3,3))
 O=np.kron(left,right.conj().T)
 Q = mm(mm(dag(O), Q), O)
 Y = mm(mm(dag(O), Y), O)
 l/=l[0]
 s,r=l[1:]
 S=np.diag(np.sqrt(l))
 F=np.kron(S,S)
 M = mm(mm(F, pt(Y) - lam * I), F)
 assert norm(mm(M, e)) < 1e-10
 X = mm(mm(mm(mm(K, F), I + t * pt(P0) - lam * I), F), K)
 delta=norm(P0-Q)
 assert norm(M-X)<t*delta+d+1e-10
 W = mm(mm(mm(mm(K, F), I + t * pt(P0)), F), K)
 def limit(L):
    return min(b for i,j in [(0,1),(0,2),(1,2)] for b in
        (-3*L[4*i,4*j].real,1.5*(L[3*i+j,3*i+j]+L[4*i,4*j]).real))
 c=limit(W)
 assert limit(X)>=c-2.5*lam-1e-10
 assert t*delta+d<.35*limit(X)
 assert (lam+d)*sum(l*l)+1e-10>=sum(l*l)-t*(s+r+s*r-r*r)+.5*t*r*(s-r)*delta**2
assert count>100
print(count,"shifted spectral tests passed")
# Detect a false extension of the threshold to any larger coefficient.
assert eigvalsh(pt(I+(t+1e-5)*P0))[0]<-1e-6
print("Larger coefficient fails the PPT test at the reference as expected")
