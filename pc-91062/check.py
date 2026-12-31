"""PC-91062. Exact rational checks, Python 3.10+ standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import comb, prod
from collections import Counter
from random import Random

def corner():
    f=[Q(5,6),Q(4,5),Q(3,4)]
    assert prod(f)==Q(1,2)
    assert [(1-t)*prod(f[:i]) for i,t in enumerate(f)]==[Q(1,6)]*3
    # Acoustic eigenvalues 7/3 and 1, normalized shear jumps have weight 1/2.
    g=[Q(1,7)]*2+[Q(1,3)]
    a,x,y=[b+Q(1,2)/(Q(1,b)+r/2) for b,r in zip([3,2,2],g)]
    assert (a,x,y)==(Q(72,17),Q(23,8),Q(11,4))
    assert a/3==Q(24,17)
    lo=(2*x+3*y)/10
    assert lo==Q(7,5)>Q('1.399900806465139')>Q('1.3999008064651205')>Q(56925,40672)
    for l in (2,3,5,10,25,100):
        t=Q(1,l)
        rho=1-5*t/6
        X,Y=x,y
        for j in range(24):
            X,Y=X-t*(X-Y)/2,Y+t*(X-Y)/3
            assert 2*X+3*Y==14 and X-Y==(x-y)*rho**(j+1)
        exp_cost=4*t*t*(x-y)**2/(y*y*(1-rho*rho))
        assert exp_cost <= 5*t*(x-y)**2/(y*y)
    print("Half fraction and seed:",a,x,y,". Limiting shear:",lo)

def bounds():
    def avg(v):
        return sum(v)/2
    z=[1-Q(6,17)*u for u in (Q(-1,2),Q(1,2))]
    assert avg(z)==1 and z[0]*7==z[1]*10
    assert avg([k*w*w+Q(4,3)*(w-1)**2 for k,w in enumerate(z,1)])==Q(24,17)
    b=-Q(140,103)
    a=Q(3,2)-b/5
    assert 2*a/3+2*b/15==1
    Y=(2*a+b)**2/15+Q(14,45)*(a+2*b/7)**2+16*b*b/175
    s=-1/(Q(3,2)+Y)
    assert Y==Q(223,206) and s==-Q(103,266)
    assert Q(3,2)+s/2+s*s*(Q(3,2)+Y)/4==Q(1493,1064)
    assert s*s*b*b/5==Q(20,361)
    assert Q(4,245*12)+Q(1,105)==Q(8,735)
    assert Q(1,64)-Q(15,64)+Q(75,64)==Q(61,64)<1
    assert 4**6>1+15*4**4
    assert Q(4,3)**2*4**3<114
    assert (2*Q(16,3))**2*114<114**2
    beta=Q(1,625)
    assert beta*beta/3+Q(25,14)*beta+114*beta/25<Q(8,735)
    delta=Q(20,361)*beta**2
    assert delta>280*Q(1,2_000_000_000)
    top=Q(1493,1064)-delta
    assert top>Q(7,5)
    print("Separation:",delta,". Strict upper:",top,". Factor vs former separation:",delta*2_000_000_000)

def contractions():
    # Independent mixed determinant expansion on integer symmetric tensors
    # specified by the 15 unordered multi-indices.
    R=range(3)
    pairs=list(product(R,repeat=2))
    quads=list(product(R,repeat=4))
    def det(H):
        return sum(H[0,i]*(H[1,(i+1)%3]*H[2,(i+2)%3]-H[1,(i+2)%3]*H[2,(i+1)%3]) for i in R)
    rand=Random(91062)
    for trial in range(32):
        coeff={u:rand.randint(-9,9) for u in sorted(set(tuple(sorted(i)) for i in quads))}
        W={u:Q(coeff[tuple(sorted(u))]) for u in quads}
        H={(i,j):sum(W[i,j,a,a] for a in R) for i,j in pairs}
        u=sum(H[i,i] for i in R)
        A={(i,j):H[i,j]-(i==j)*u/3 for i,j in pairs}
        B={}
        for i,j,k,l in quads:
            e=(i==j)*A[k,l]+(i==k)*A[j,l]+(i==l)*A[j,k]+(j==k)*A[i,l]+(j==l)*A[i,k]+(k==l)*A[i,j]
            z=(i==j)*(k==l)+(i==k)*(j==l)+(i==l)*(j==k)
            B[i,j,k,l]=W[i,j,k,l]-e/7-z*u/15
        assert all(sum(B[i,j,k,k] for k in R)==0 for i,j in pairs)
        a2=sum(v*v for v in A.values())
        b2=sum(v*v for v in B.values())
        tr=sum(A[i,j]*A[j,k]*A[k,i] for i,j,k in product(R,repeat=3))
        L=sum(A[i,j]*A[k,l]*B[i,j,k,l] for i,j,k,l in quads)
        P=sum(A[i,j]*B[i,a,b,c]*B[j,a,b,c] for i,j,a,b,c in product(R,repeat=5))
        mixed=sum(det({(i,j):H[i,j]+s*W[i,j,a,b] for i,j in pairs})-det(H)
                  for a,b in pairs for s in [-1,1])
        assert det(H)==u**3/27-u*a2/6+tr/3
        assert mixed==2*u**3/45-3*u*a2/35+10*tr/49-u*b2/3-2*L/7+2*P
    print("Mixed determinant identities:",trial+1,"integer tests in all 15 coordinates")

def sorting():
    # Nontrivial population ties, with exact optimal half selection.
    checks=0
    for data in ((-1,-1,0,1),(-1,0,0,1),(-1,-1,1,1),(1,1,1,1),(0,1,1,1)):
        target=Q(sum(sorted(data)[:2]),4)
        for m in (1,2,3):
            samples=product(data,repeat=2*m)
            real=Q(sum(sum(sorted(s)[:m]) for s in samples),2*m*len(data)**(2*m))
            assert real>=target and (real-target)**2<=Q(1,8*m)
            for k in (1,2,3):
                atoms=Counter()
                for x in data:
                    p=Q(1+x,2)
                    for i in range(k+1):
                        atoms[i]+=comb(k,i)*p**i*(1-p)**(k-i)/len(data)
                val=Q(-1,2)
                for j in range(1,k+1):
                    F=sum(atoms[i] for i in range(j))
                    val+=sum((m-i)*comb(2*m,i)*F**i*(1-F)**(2*m-i) for i in range(m))/(m*k)
                assert (val-real)**2<=Q(1,k)
                brute=sum(Q(sum(2*i-k for i in sorted(row)[:m]),2*m*k)*prod(atoms[i] for i in row)
                          for row in product(range(k+1),repeat=2*m))
                assert val==brute
                checks+=1
    print("Balanced moment vs exhaustive order statistics:",checks,"exact tests")

def powers():
    # Toy two-dimensional unit ball. Check the total even degree moments
    # against direct radial integration, and then a polynomial including t.
    def radial(p):
        def df(i):return prod(range(1,2*i,2))
        return sum(Q(comb(p,j)*df(j)*df(p-j),prod(2+2*i for i in range(1,p+1)))
                   for j in range(p+1))
    for q in range(1,12):
        assert radial(q)==Q(1,q+1)
        # E[((t-1)+r^2)^q] on t in [1,2], compared to direct integration.
        val=sum(comb(q,i)*radial(i)/(q-i+1) for i in range(q+1))
        assert val==Q(2**(q+2)-2,(q+1)*(q+2))
    print("Ball monomial and interval rules:",q,"powers")

if __name__=='__main__':
    corner()
    bounds()
    contractions()
    sorting()
    powers()
