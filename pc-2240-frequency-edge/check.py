"""Check the jump algebra and small-torus twist numerics. Python 3 with NumPy."""
from itertools import product
from math import sqrt,pi
import numpy as np
assert __debug__
def jump(p,x,eta,b):
    return np.array([sqrt((1+eta)/2)*(p+1j*b*x),sqrt((1-eta)/2)*(p-1j*b*x),b*p*x])
def local():
    for eta in [0,.25,.5,1]:
        for b in [-.5,.5]:
            for p,q,x,y in product([-1,1],repeat=4):
                a=jump(p,x,eta,b)
                c=jump(q,y,eta,b)
                assert abs(np.vdot(a,a)-1.5)<1.e-13
                g=1j*np.vdot(c,a)
                ref=1j*(p*q+b*b*x*y*(1+p*q))+eta*b*(p*y-q*x)
                assert abs(g-ref)<1.e-13
                if p==1 and q==-1:
                    assert abs(g-(-1j+eta*b*(y+x)))<1.e-13
                    assert abs(g-1j*np.vdot(c[:2],a[:2]))>.2
                assert abs(g.real-eta*b*(x+y))<=int(p==-1)+int(q==1)+1.e-12
    print("PASS: all spin and orbital parities, scalar loss, block comparison and missing-partner control")

Z=np.diag([1.,-1.])
X=np.array([[0.,1.],[1.,0.]])
Y=np.array([[0.,-1j],[1j,0.]])
def bloch(x,y,m):
    return X*np.sin(x)+Y*np.sin(y)+(m+np.cos(x)+np.cos(y))*Z

def free():
    for eta in [.25,1]:
        for s in [0,.25,.5,.75,1]:
            for m in [1.5-eta*s,1.5+eta*s]:
                gap=min(abs(m-2),abs(m),abs(m+2))
                val=min(np.linalg.eigvalsh(bloch(x,y,m))[1] for x,y in product(np.linspace(0,2*pi,17),repeat=2))
                assert abs(val-gap)<1.e-10
                if eta==.25:assert gap>=.25
                if eta==1 and s==.5 and m>1.5:assert gap==0
    print("PASS: free bands on both paths and the exact critical twist")

# Four cells, two orbitals each. Build the four-particle action from scratch.
cells=np.array(list(product(range(2),repeat=2)))
states=[s for s in range(256) if s.bit_count()==4]
ix={s:i for i,s in enumerate(states)}
D=len(states)
lift=np.zeros((8,8,D,D))
v=np.zeros(D)
for col,x in enumerate(states):
    v[col]=sum((((x>>(2*j))&1)-.5)*(((x>>(2*j+1))&1)-.5) for j in range(4))
    for j in range(8):
        if not x&(1<<j):continue
        y=x^(1<<j)
        for i in range(8):
            if y&(1<<i):continue
            exponent=(x%2**j).bit_count()+(y%2**i).bit_count()
            lift[i,j,ix[y^(1<<i)],col]=(-1)**exponent

def torus(tx,ty,m,u):
    h=np.zeros((8,8),complex)
    for k in pi*cells+np.array([tx,ty])/2:
        vec=np.exp(1j*cells @ k)/2
        h+=np.kron(np.outer(vec,vec.conj()),bloch(*k,m))
    a=np.einsum('ij,ijkl->kl',h,lift)+np.diag(u*v)
    assert np.linalg.norm(a-a.conj().T)<1.e-10
    return a

def line(m,u,top,mesh=10):
    V=np.empty((mesh,mesh,D),complex)
    gaps=[]
    for i,j in product(range(mesh),repeat=2):
        H=torus(2*pi*i/mesh,2*pi*j/mesh,m,u)
        eig,W=np.linalg.eigh(H)
        if top:
            V[i,j]=W[:,-1].conj()
            gaps.append(eig[-1]-eig[-2])
        else:
            V[i,j]=W[:,0]
            gaps.append(eig[1]-eig[0])
    assert min(gaps)>.1
    return V

def links(V,axis):
    a=np.sum(V.conj()*np.roll(V,-1,axis=axis),axis=2)
    assert np.min(abs(a))>.25
    return a/abs(a)

def chern(K,B):
    x,y=[links(K,j)*links(B,j) for j in [0,1]]
    angle=np.angle(x*np.roll(y,-1,axis=0)*np.roll(x,-1,axis=1).conj()*y.conj())
    assert np.max(abs(angle))<pi*.8
    return np.sum(angle)/(2*pi)

def interacting():
    # Finite illustration, independent of the smallness condition in the proof.
    for shift,want in [(0,2),(.25,2),(1,1)]:
        K=line(1.5-shift,.07,False)
        B=line(1.5+shift,.07,True)
        assert abs(chern(K,B)-want)<1.e-8
    h=torus(.66,1.12,1.5,.07)
    m=torus(.66,1.12,2.5,.07)-h
    assert np.linalg.norm(h @ m-m @ h)>1
    print("PASS: half-filled 2 by 2 interacting torus, common-twist Chern counts 2, 2, 1 and a nonzero commutator")
local()
free()
interacting()

def direct_dynamics():
    # One-cell stress test using all 64 components of a vectorized density matrix.
    # The active Fock basis is empty, orbital 1, orbital 2, both.
    eye=np.eye(8)
    Z1=np.diag([1.,-1.,1.,-1.])
    Z2=np.diag([1.,1.,-1.,-1.])
    def active(m):
        h=.07*Z1 @ Z2/4+np.zeros((4,4),complex)
        h[1:3,1:3]+=m*Z+.41*X+.27*Y
        return h
    H=np.kron(np.eye(2),active(1.5))+np.kron(3*(np.eye(2)-Z),np.eye(4))
    P=np.kron(Z,np.eye(4))
    for eta in (.25,1.):
        J=[]
        for b,a in [(.5,Z1),(-.5,Z2)]:
            A=np.kron(np.eye(2),a)
            for sign in (-1,1):
                J.append(sqrt((1+sign*eta)/2)*(P+1j*sign*b*A))
            J.append(b*P @ A)
        loss=sum(j.conj().T @ j for j in J)
        assert np.allclose(loss,3*eye)
        eff=H-.5j*loss
        recycle=sum(np.kron(j,j.conj()) for j in J)
        target=[8*i+j for i in range(4) for j in range(4,8)]
        other=[i for i in range(64) if i not in target]
        for s in (0,.5,1):
            G=-1j*(np.kron(eff,eye)-np.kron(eye,eff.conj()))+s*recycle
            if s==1:
                assert np.linalg.norm(eye.ravel() @ G)<1.e-11
            K=1j*G
            trim=K[np.ix_(target,target)]
            ref=np.kron(active(1.5-s*eta),np.eye(4))-np.kron(np.eye(4),active(1.5+s*eta).T)
            ref-=np.eye(16)*(6+1j*(3+2*s))
            assert np.linalg.norm(trim-ref)<1.e-11
            assert not np.any(K[np.ix_(target,other)])
            bottom=np.min(np.linalg.eigvals(trim).real)
            outside=np.min(np.linalg.eigvals(K[np.ix_(other,other)]).real)
            assert outside>=bottom+4-1.e-10
    print("PASS: 64-dimensional direct generator, target block, trace preservation at s=1 and frequency penalty")
direct_dynamics()
