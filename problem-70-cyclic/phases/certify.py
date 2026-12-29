"""Exact finite certificate for the two-coherence theorem. Python 3.9+, no dependencies."""
from itertools import combinations, permutations, product
from math import gcd
import hashlib
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def normal(a):
    m=gcd(*a)
    return tuple(x//m for x in a) if m else tuple(a)

def cross(rows):
    """Right kernel generator for five independent rows of length six, or None.
    Integer elimination with no row division other than by a common factor.
    """
    m=list(map(tuple,rows))
    pivots=[]
    for j in range(6):
        s=len(pivots)
        if s==5:break
        k=next((k for k in range(s,5) if m[k][j]),None)
        if k is None:continue
        m[s],m[k]=m[k],m[s]
        pivot=m[s][j]
        for i in range(s+1,5):
            b=m[i][j]
            if b:m[i]=normal([pivot*x-b*y for x,y in zip(m[i],m[s])])
        pivots.append(j)
    if len(pivots)<5:return None
    z=[int(i not in pivots) for i in range(6)]
    for row,j in zip(reversed(m),reversed(pivots)):
        v=dot(row,z)
        z=[row[j]*a for a in z]
        z[j]=-v
    return normal(z)

def test(a,b,c):
    return tuple(sorted((a*a,b*b,c*c,a*b,a*c,b*c,-a*b,-a*c,-b*c)))
T=(test(3,1,0),test(3,2,1))
def orders():
    # Each block has three consecutive-in-local-order labels +,0,-.
    # Quotient by block permutation: block 0 appears first, block 1 before 2.
    seq=range(9)
    for ij in combinations(range(1,9),2):
        p=(0,)+ij
        rem=[i for i in seq if i not in p]
        for kl in combinations(rem[1:],2):
            q=(rem[0],)+kl
            groups=(p,q,tuple(i for i in rem if i not in q))
            L=[[0]*6 for i in seq]
            for j,g in enumerate(groups):
                for i,k in zip(g,(1,0,-1)):
                    L[i][2*j:2*j+2]=[1,k]
            yield L

def cone():
    rays=set()
    seen=0
    bases=0
    for L in orders():
        seen+=1
        H=[tuple(a-b for a,b in zip(x,y)) for x,y in zip(L,L[1:])]
        H.append(tuple(L[8]))
        H.extend(tuple(dot(u,v) for v in zip(*L)) for u in T)
        assert len(H)==11
        for base in combinations(H,5):
            bases+=1
            v=cross(base)
            if v is None:continue
            if sum(v[::2])<0:v=tuple(-a for a in v)
            if not all(dot(a,v)>=0 for a in H):continue
            assert any(v) and all(not dot(a,v) for a in base)
            key=tuple(x for row in sorted(zip(v[::2],v[1::2])) for x in row)
            assert all(a>=b>=0 for a,b in zip(key[::2],key[1::2]))
            rays.add(key)
    print("Orders, active sets, distinct rays",seen,bases,len(rays))
    assert (seen,bases,len(rays))==(280,129360,134)
    print("Sorted rays SHA256",hashlib.sha256(repr(sorted(rays)).encode()).hexdigest())
    return sorted(rays)

def angles():
    # In units of 1/420. Intersection of x<=1, 12x+5y<=13, x+y<=17/12
    # and their transposes. Only maximal vertices in the product order are needed.
    W={(0,420,84),(0,355,240)}
    assert 12*420+5*84==13*420==12*355+5*240
    assert (355+240)*12==17*420 and 17**2>=2*12**2
    S=sorted({p for a in W for p in permutations(a)})
    return list(product(sorted(W),S,S))

def matrix(ray,angles):
    # Common scale 42000 for D - B - tr(rho)/300 I.
    d=ray[::2]
    M=[[0]*9 for i in range(9)]
    for j in range(9):
        M[j][j]=42000*d[j//3]-420*sum(d)
    for i,row in enumerate(angles):
        for j,t in enumerate(row):
            w=100*t*ray[2*i+1]
            for x,y in ((3*i+(j+1)%3,3*i+(j+2)%3),
                        (3*((i+1)%3)+j,3*((i+2)%3)+j)):
                M[x][y]-=w
                M[y][x]-=w
    return M

def spd(M):
    # Symmetric Bareiss elimination, the pivots are the leading principal minors.
    den=1
    for k in range(9):
        p=M[k][k]
        if p<=0:return False
        for i in range(k+1,9):
            for j in range(i,9):
                u=p*M[i][j]-M[k][i]*M[k][j]
                q,r=divmod(u,den)
                assert r==0
                M[i][j]=q
        den=p
    return True

def run():
    for u in T:print("Increasing PT test spectrum",u)
    assert T[0]==(-3,0,0,0,0,0,1,3,9)
    assert T[1]==(-6,-3,-2,1,2,3,4,6,9)
    X=cone()
    S=angles()
    print("Angular cases",len(S))
    count=0
    for ray in X:
        for a in S:
            assert spd(matrix(ray,a)),(ray,a)
            count+=1
    assert count==38592
    print("Positive definite at reserve trace/300",count)
    # Coarser (4,3) tangent, with a 1/3 endpoint, is insufficient at this reserve.
    W={(0,420,140),(0,300,300)}
    A=sorted({p for a in W for p in permutations(a)})
    assert (15,7,15,7,15,7) in X
    assert any(not spd(matrix((15,7)*3,a)) for a in product(sorted(W),A,A))
    print("Insufficient angular resolution detected by mutation test")
if __name__=='__main__':run()
