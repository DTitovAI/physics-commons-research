"""Independent small-scale tests. Python 3.9+, NumPy. No data downloads."""
from fractions import Fraction as F
from itertools import product, combinations, permutations
from math import prod
import numpy as np

P=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
basis=np.array([np.kron(p,q) for p,q in product(P,repeat=2)])
def pure(n,rng):
    r=rng.normal(size=(n,4))+1j*rng.normal(size=(n,4))
    r=r/np.linalg.norm(r,axis=1)[:,None]
    return np.einsum("bi,kij,bj->bk",r.conj(),basis,r).real.reshape(-1,4,4)

def width():
    rng=np.random.default_rng(12852)
    n=8192
    x,y=pure(n,rng),pure(n,rng)
    y[:,2,:]*=-1
    u=rng.random(n)
    z=x*u[:,None,None]-y*(1-u)[:,None,None]
    sv=np.linalg.svd(z[:,1:,1:],compute_uv=False)[:,-1]
    excess=(z*z).sum(axis=(1,2))-4*(u**2+(1-u)**2)
    assert (excess>1e-5).any() and (excess-sv**2<1e-10).all()
    # Same Bell input versus the partial transpose of a singlet
    # permits a full-rank difference of squared length three at equal weights.
    first=np.diag([1,1,-1,1])/2
    second=np.diag([1,-1,1,-1])/2
    assert np.sum((first-second)**2)==3
    print("opposite transpose pairs:",n,"unprojected failure observed, all projected bounds passed")

def multiply_units(a,b):
    if not a or not b:return a+b,1
    if a==b:return 0,-1
    return 6-a-b,(1 if (b-a)%3==1 else -1)
def quaternion(N):
    T=np.zeros([4]*N,dtype=int)
    for row in product([1,2,3],repeat=N):
        a,s=0,1
        for x in row:
            a,eps=multiply_units(a,x)
            s*=eps
        if a==N%2:T[row]=s
    return T

def orientation():
    def eps(a,b,c):return (b-a)*(c-a)*(c-b)//2
    def pairing(a,b,c,d):
        return (int(a==b and c==d),int(a==c and b==d),int(a==d and b==c))
    J={idx:0 for idx in product(range(3),repeat=3)}
    for cols in product(permutations(range(3)),repeat=4):
        sign=prod(eps(*col) for col in cols)
        p,q,r=[pairing(*row) for row in zip(*cols)]
        for a,b,c in J:J[a,b,c]+=sign*p[a]*q[b]*r[c]
    assert all(val==[0,36,12,6][len(set(idx))] for idx,val in J.items())
    assert sum((-1)**idx.count(1)*val for idx,val in J.items())==72
    print("alternating invariant: 36,12,6 by pairing type, signed sum 72")

def check_example():
    for n in range(3,9):
        ss=int(np.sum(quaternion(n)**2))
        assert 4*ss==3**n+2+(-1)**n
        assert ss <= 21*3**(n-4) if n>=4 else ss==7
    T=quaternion(4)
    M=np.zeros((16,16),complex)
    for j in zip(*np.nonzero(T)):
        a=np.ones((1,1))
        for b in j:a=np.kron(a,P[b])
        M+=T[j]*a
    assert np.trace(M)==0 and (M@M).trace()==16*21
    # Check both sides in physical coordinates. The plane witness is (I + M)/16.
    H=(np.eye(16)+M)/16
    for delta in [0,.0001]:
        state=(np.eye(16)-(1+delta)*M/21)/16
        assert np.linalg.eigvalsh(state)[0]>0
        score=(H@state).trace().real
        assert abs(score+delta/16)<1e-12
        assert abs((state@state).trace().real-1/16-(1+delta)**2/336)<1e-13
    print("quaternion counts N=3..8 passed. N=4 boundary and strict outer point positive")
    print("s4=21, r4^2=",F(1,336)," A4=",F(16,22),sep="")

def scalar():
    q=F(7,15)
    assert max(2*q*q,4*q*q-F(3,5)*q)<F(3,5)
    r=F(7,10)+2*q*q-q/2
    L=3+3*q*q-F(3,5)*q
    assert (F(33,10)*q)**2-r*(L-r)==F(28777,202500)
    assert (2*F(250,19)-F(43,5))/36+F(8,6)-F(9,5)==F(29,1140)
    for sq,caps in [
        ([F(1,3),F(14,3),7**2],[58,217,700]),
        ([F(2,3),F(49,8),F(119,3)],[82,248,630]),
        ([F(7,4),F(49,8),F(91,3)],[133,248,551])]:
        assert all(s<=F(cap,100)**2 for s,cap in zip(sq,caps)) and sum(caps)<1000
    print("rational scalar endpoints and the three layer intervals passed")

def contractions():
    # Compare direct one-site and conditional-three-site norms with the sum identities.
    rng=np.random.default_rng(314159)
    for _ in range(80):
        T=rng.integers(-8,9,size=(4,4,4,4))
        T[0,0,0,0]=1
        energy=[sum(int(T[I])**2 for I in np.ndindex(T.shape) if sum(i!=0 for i in I)==k) for k in range(5)]
        _,A,B,C,E=energy
        S=A+B+C+E
        ps=0
        l=rhs=0
        for i in range(4):
            U=np.moveaxis(T,i,0)
            P0=int((U[0]**2).sum()-1)
            ps+=P0
            for j in range(3):
                for k,h in product([1,2,3],[-1,1]):
                    Y=np.moveaxis(U[0]+h*U[k],j,0)
                    c=Y[0,0,0]
                    l+=int((Y**2).sum()-c*c)
                    rhs+=int(7*c*c+4*(Y[1:,0,0]**2).sum())
        assert ps==3*A+2*B+C
        assert l==6*(4*S+2*ps-A)
        assert rhs==6*(84+19*A)+16*B
    print("80 arbitrary coefficient arrays, all ordered contractions in (7) passed")

def grid(h):
    for i,j,k in product(range(-h,h+1),range(-h,h+1),[-1,1]):
        t=i*i+j*j
        yield tuple(F(a,h*h+t) for a in (2*h*i,2*h*j,k*(h*h-t)))

def det(B):
    if len(B)==1:return B[0][0]
    return sum((-1)**i*v*det([r[:i]+r[i+1:] for r in B[1:]]) for i,v in enumerate(B[0]))
def vertices_1():
    # Small analogue of (10). The one-qubit ideal has t=1 as its only value.
    rows=sorted(set(grid(2)))
    assert all(sum(a*a for a in r)==1 for r in rows)
    best=0
    for B in combinations(rows,3):
        d=det(B)
        if not d:continue
        x=[det([r[:j]+(-1,)+r[j+1:] for r in B])/d for j in range(3)]
        if all(sum(a*b for a,b in zip(x,r))>=-1 for r in rows):
            best=max(best,sum(a*a for a in x))
    assert F(9,16)*best<=1<=best
    print("one-site grid check only. V2 =",best,"interval contains 1")

if __name__=="__main__":
    width()
    scalar()
    contractions()
    orientation()
    check_example()
    vertices_1()
