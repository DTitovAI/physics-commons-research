"""Integer tests for the 8-dimensional construction. No SDP solver or analyst code."""
from itertools import product, combinations
from fractions import Fraction
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def add(*vs):return [sum(u) for u in zip(*vs)]
def sq(v):return dot(v,v)
def cut(v,l,b):return [x if h[l]==b else 0 for h,x in zip(basis,v)]
def reduced(v,l):
    one=sum(x*y for h,x,y in zip(basis,v,(v[n^(4>>l)] for n in range(8))) if h[l]==0)
    return (sq(cut(v,l,0)),sq(cut(v,l,1)),one)
def project_q(v,j):
    t=(-1)**j
    u=[x+t*v[i^1] for i,x in enumerate(v)]
    assert all(x%2==0 for x in u)
    return [x//2 for x in u]
basis=list(product((0,1),repeat=3))
bits=(0,1)
def run(a):
    N=dot(a,a); norm=8*N
    w={(i,j):[a[2*(r^i)+(s^j)]*(-1)**(j*(i^k)) for r,s,k in basis] for i,j in product(bits,repeat=2)}
    v=[add(w[i,0],w[i,1]) for i in bits]
    psi=add(*v)
    assert sq(psi)==norm and dot(v[0],v[1])==0 and sq(v[0])*2==norm
    assert dot(psi,v[0])==sq(v[0])
    for i,j in w:assert project_q(v[i],j)==w[i,j]
    E=8*(a[2]**2+a[3]**2); F=8*(a[1]**2+a[3]**2)
    assert sum(sq(cut(v[i],0,1-i)) for i in bits)==E
    assert sum(sq(cut(w[i,j],1,1-j)) for i,j in w)==F
    assert sum(sq(cut(project_q(psi,j),1,1-j)) for j in bits)==F
    # Reduced differences on the two prescribed single-qubit registers.
    for pair,e in [([reduced(v[i],0) for i in bits],E),([add(*[reduced(w[i,j],1) for i in bits]) for j in bits],F)]:
        assert [x-y for x,y in zip(*pair)]==[norm//2-e,e-norm//2,0]
    u=[cut(w[i,j],2,k) for i,j,k in basis]
    assert sum(map(sq,u))==norm
    # Evaluate all events from actual branch coordinates and no assumed optimal mask.
    diffs=[]
    for mask in range(256):
        part=[u[n] for n in range(8) if (mask>>n)&1]
        diffs.append(sq(add(*part))-sum(map(sq,part)))
    sat=sum(1<<h for h,(i,j,k) in enumerate(basis) if j==0 or i==k)
    ans=8*sum(x*y for x,y in combinations(a,2))
    assert diffs[sat]==ans==max(map(abs,diffs))
    return Fraction(ans,norm)
if __name__=='__main__':
    cases=[run(a) for a in product(range(4),repeat=4) if any(a)]
    assert run((1,1,1,1))==Fraction(3,2) and run((4,3,0,0))==Fraction(12,25)
    print('Integer checks:',len(cases),'couplings x 256 events =',256*len(cases),'checks. Center',run((1,1,1,1)))
    print('Small-error lower bound for t=(n,2,2,1), e=5/(n²+9):')
    for n in (20,200,2000):
        f=run((n,2,2,1)); print(n, f, 'F/sqrt(e) at least', round(float(f)*((n*n+9)/5)**.5,7))
