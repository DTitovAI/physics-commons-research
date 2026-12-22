"""Finite controls for the two-metric argument, not a proof. NumPy + standard library."""
import numpy as np
from fractions import Fraction as F
from functools import reduce
from itertools import product
rng = np.random.default_rng(90200)
def kron(*x):return reduce(np.kron,x)
def adj(a):return a.conj().T
def H(a):return (a+adj(a))/2
def tr(a):return np.trace(a).real
def root(a):
    l,u=np.linalg.eigh(a)
    assert min(l)>0
    return (u*l**0.5)@adj(u)
def inv(a):return np.linalg.inv(a)
def herm(n):
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return H(a)
def core(n):
    a=herm(n)
    l=np.linalg.eigvalsh(a)
    return np.eye(n)+3.99*(a-l[0]*np.eye(n))/(l[-1]-l[0])
def norm(a):return a/tr(a)
def omega(n):
    x=np.eye(n).ravel()
    return np.outer(x,x)
def gamma(a,d):return a.reshape(d,d,d,d).transpose(0,3,2,1).reshape(d*d,d*d)
def leg(a,i,dims):
    m=len(dims)
    order=[i]+[j for j in range(m) if i!=j]
    b=a.reshape(dims+dims).transpose(order+[j+m for j in order])
    n=dims[i]
    return np.einsum('ijlj->il',b.reshape(n,a.shape[0]//n,n,-1))
def lift(a,i,dims):return kron(*[a if j==i else np.eye(n) for j,n in enumerate(dims)])
def VHK(a,x):
    s,u=np.linalg.eigh(a)
    z=abs(adj(u)@x@u)**2
    t=s*s[:,None]
    return np.array([np.sum(m*z) for m in [(s+s[:,None])/2,2*t/(s+s[:,None]),np.sqrt(t)]])
def link(C,A,B):
    n=A.shape[0]
    f=kron(root(A),root(B))
    rho=norm(f@C@f)
    mats=[leg(rho,i,[n,n]) for i in [0,1]]
    ss=[]
    for a in mats:
        s,u=np.linalg.eigh(a)
        ops=[]
        for i in range(n):
            for j in range(n):
                X=np.zeros((n,n),complex)
                X[i,j]=1 if i<=j else 1j
                X=H(X)
                T=u@X@adj(u)
                ops.append(T/VHK(a,T)[1]**0.5)
        ss.append(ops)
    # Include identity rather than numerically removing a null direction.
    T=np.array([[tr(rho@kron(x,y)) for y in ss[1]] for x in ss[0]])
    sv=np.linalg.svd(T,compute_uv=False)
    if sv[0]>1+1.e-9:return sv[0]
    assert abs(sv[0]-1)<1.e-9
    return sv[1]
def linearization():
    dims=[2,3,2,2]
    n=reduce(lambda a,b:a*b,dims)
    G=core(n)
    A=[norm(core(j)) for j in dims]
    R=root(kron(*A))
    rho=norm(R@G@R)
    m=[leg(rho,i,dims) for i in range(len(dims))]
    X=[herm(n) for n in dims]
    X=[x-np.eye(len(x))*tr(a@x) for a,x in zip(m,X)]
    dA=[root(a)@x@root(a) for a,x in zip(A,X)]
    def out(i,t):
        return leg(G@kron(*[np.eye(dims[i]) if j==i else a+t*da for j,(a,da) in enumerate(zip(A,dA))]),i,dims)
    IN=OUT=0.
    for i,x in enumerate(X):
        B=out(i,0)
        Z=tr(A[i]@B)
        db=(out(i,1.e-5)-out(i,-1.e-5))/(2.e-5)
        a=root(A[i])
        b=root(B)
        U=inv(root(m[i]))@a@b/np.sqrt(Z)
        y=H(inv(b)@db@inv(b))
        Y=U@y@adj(U)
        assert abs(tr(m[i]@Y))<1.e-7
        test=herm(len(x))
        rhs=sum(tr(rho@lift(test,i,dims)@lift(z,j,dims)) for j,z in enumerate(X) if i!=j)
        assert abs(rhs-tr(root(m[i])@test@root(m[i])@Y))<1.e-7
        assert np.allclose(VHK(m[i],Y),VHK(b@A[i]@b/Z,y))
        IN+=VHK(m[i],x)[0]
        OUT+=VHK(m[i],Y)[1]
    assert 0<=OUT<IN
def example():
    I=np.eye(3)
    X=np.array([[0,1,0],[1,0,0],[0,0,0.]])
    Z=np.diag([1.,-1.,0.])
    J=np.ones((3,3))
    D=np.diag([0.,1.,2.])
    F2=np.diag([0.,0.,1.])
    v=np.diag([1.,1.,0.]).ravel()/np.sqrt(2)
    P=kron(np.outer(v,v),F2,F2)
    def channel(a):
        b=F2@a@F2
        b[:2,:2]=(2*a[:2,:2]+np.trace(a[:2,:2])*np.eye(2))/4
        return b
    def build(fun):
        r=kron(J,I,I,I)+kron(I,J,I,I)+kron(I,I,fun(D),I)+kron(I,I,I,fun(D))
        r+=2*np.eye(81)+kron(Z,I,fun(X),I)+kron(I,Z,I,fun(X))
        return np.eye(81)+3.8*P+0.001*r
    G=build(channel)
    B=build(lambda x:x)
    for h in [G,B]:
        assert 4.7<np.linalg.cond(h)<5
    assert min(np.linalg.eigvalsh(G.reshape(3,27,3,27).transpose(2,1,0,3).reshape(81,81)))<-.85
    tail=leg(G,2,[3]*4)
    head=leg(G,0,[3]*4)
    assert np.allclose(np.diag(np.diag(tail)),tail)
    assert np.min(np.diff(np.diag(tail)))>0.001
    assert np.min(abs(head))>0.001
    C=sum(kron(channel(np.outer(x,y)),np.outer(x,y)) for x,y in product(I,repeat=2))
    assert np.min(np.linalg.eigvalsh(gamma(C,3)))<0
    for i in range(3):
        a,b=herm(3),herm(3)
        assert abs(tr(C@kron(a,b))-tr(channel(a)@b.T))<1.e-9
    print("Oriented K5 example, transpose and marginal checks OK")
if __name__=='__main__':
    for d in [2,3,4]:
        for j in range(5):
            a,b=norm(core(d)),norm(core(d))
            for C in [np.eye(d*d)+2*omega(d),np.eye(d*d)-0.5*gamma(omega(d),d),
                      np.eye(d*d)+2*(core(d*d)/4.99)]:
                assert link(C,a,b)<=1+1.e-9
    print("45 filtered harmonic tests OK")
    for j in range(8):linearization()
    print("8 four-leg complex derivative tests OK")
    example()
    for b in [F(201,100),F(5,2),F(4),F(100)]:
        e=(b-2)/(6*b)
        assert 2*e+2*b*e*e-b*e*(1-e)<0
        assert link(np.eye(4)+float(b)*omega(2),*[np.diag([1-float(e),float(e)])]*2)>1
    print("Four all-filter failure controls above b=2 OK")
