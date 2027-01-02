"""Independent direct Hermitian diagonalization. Needs NumPy only."""
import numpy as np
import math
def adj(a):return a.T.conj()
def polar(v):
    a,_,b=np.linalg.svd(v,full_matrices=False)
    return a@b
I=np.eye(2)
J=np.eye(4)
Z=I*0
sz=np.diag([1.,-1.])
Gamma=np.block([[Z,sz],[sz,Z]])
bad=np.block([[Z,I],[I,Z]])
U=J[:,:2]
F=np.diag([0.,0.,-2.,-2.])
# A momentum with three nonzero components and a noncommuting high block.
H=np.array([[.9,-.2+.3j],[-.2-.3j,1.1]])
L=np.array([[1.3,.1-.4j],[.1+.4j,.7]])
A=np.block([[H,Z],[Z,L]])
assert np.linalg.norm(Gamma@(F+J)+(F+J)@Gamma)==0
assert np.linalg.norm(H@L-L@H)>.02
def single(e,c,gen=Gamma):
    # Ordinary eigenproblem after the physical boost, no Schur complement.
    a=math.cosh(c/2)
    b=math.sinh(c/2)
    G=a*J-b*gen
    inv=a*J+b*gen
    op=inv@(F+e*A)@inv
    u,V=np.linalg.eigh(op)
    assert u[1]<-.1 and u[2]>0 and u[3]<-u[1]
    V=V[:,2:]
    Uc=G@U/math.sqrt(math.cosh(c))
    P=polar(V@adj(V)@Uc)
    q=adj(P)@op@P
    # Two-point model for the alternating product. Values at the points
    # are the constant block plus or minus the orthogonal block.
    d=sum(abs(np.linalg.det(P[:2]+s*P[2:])) for s in [-1,1])*.5
    M=q/d-q@q/2
    return np.linalg.norm(M/e-H),np.linalg.norm(q/e-H),np.linalg.norm(M/e-M.real/e)
def run():
    errors=[]
    for eps in (1.e-2,1.e-3,1.e-4):
        vals=[single(eps,c) for c in (-2.,-1.,0.,1.,2.)]
        er=max(r[0] for r in vals)
        errors.append(er)
        print('epsilon %.1e   max full matrix error after scaling %.6e'%(eps,er))
    assert errors[-1]<.025*errors[0] and errors[-1]<3.e-4
    er,raw,imag=vals[-1]
    assert raw>.8 and imag>.4
    print('At c=2 the linear reading without the area gain misses by > 0.8.')
    # Deliberately lose the pointwise SL(2) assumption. The block
    # generator still anticommutes with F+J but is +/-I at the points.
    assert np.linalg.norm(bad@(F+J)+(F+J)@bad)==0
    baderr=single(1.e-4,2.,bad)[0]
    print('Control with traceful pointwise generators, error %.6e'%baderr)
    assert baderr>.8
    print('PASS')
if __name__=='__main__':run()

