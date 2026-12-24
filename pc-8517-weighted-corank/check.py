"""Independent finite tests. All integer-valued complex operations below stay exact."""
from itertools import combinations, product
from fractions import Fraction as F
from math import prod, comb

EDGES = tuple(combinations(range(5),2))
PARTITIONS = ((0,1,2),(0,0,1),(0,1,0),(0,1,1),(0,0,0))
P = (1,0,-1,1j,-1j)  # possible equal-colour multipliers p=1-b
# These small Gaussian integers are exact in binary floating point.
# In the graph tests each partial sum has modulus <= 3^5 * 3^10 < 2^24.

def colouring(v,q=3):
    return sum(prod(v[e] for e in EDGES if a[e[0]]==a[e[1]])
               for a in product(range(q), repeat=5))

def expansion(v,q=3):
    # Use the edge-subset expansion, with connected components by closure.
    active=[e for e in EDGES if v[e]!=1]
    result=0
    for size in range(len(active)+1):
        for sub in combinations(active,size):
            part=list(range(5))
            value=1
            for a,b in sub:
                aa,bb=part[a],part[b]
                part=[aa if x==bb else x for x in part]
                value*=v[a,b]-1
            result+=value*q**len(set(part))
    return result

def grouped(v,q=3):
    # Two low vertices. Condition on all five partitions of three high vertices.
    values=[]
    for pi in PARTITIONS:
        h=max(pi)+1
        p=prod(v[a,b] for a,b in combinations(range(3),2) if pi[a]==pi[b])
        def names(i):
            return [prod(v[j,i] for j in range(3) if pi[j]==c) for c in range(q)]
        s,t=names(3),names(4)
        # Component formula for two low vertices.
        Z=sum(s)*sum(t)+(v[3,4]-1)*sum(x*y for x,y in zip(s,t))
        values.append(prod(range(q-h+1,q+1))*p*Z)
        A=sum(sum(1-v[j,i] for j in range(3))-sum(1-x for x in names(i))
              for i in (3,4))
        if h==2:
            (a,b),=[(j,k) for j,k in combinations(range(3),2) if pi[j]==pi[k]]
            assert A==sum((1-v[a,i])*(1-v[b,i]) for i in (3,4))
        excess=sum(max(0,sum(v[j,i]!=1 for j in range(3))-1) for i in (3,4))
        assert A.real**2+A.imag**2<=(4*excess)**2
    return sum(values)

def incidence():
    # Exhaust all unweighted incidences of 4 terminals and 3 marked low vertices.
    pairs=list(combinations(range(4),2))
    for rows in product(range(16),repeat=3):
        t=sum(max(0,bin(m).count('1')-1) for m in rows)
        a=[sum((m>>i)&(m>>j)&1 for m in rows) for i,j in pairs]
        assert sum(sorted(a)[-2:])<=t
    print('two-pair incidence checks',16**3)

def graphs():
    for mask in range(1024):
        v={e:(P[1+(j+mask)%4] if (mask>>j)&1 else 1) for j,e in enumerate(EDGES)}
        assert colouring(v)==expansion(v)==grouped(v)
    print('labelled edge masks',1024,'direct = edge expansion = grouped')
    for x,y in product(P,repeat=2):
        assert (1-x)+(1-y)-(1-x*y)==(1-x)*(1-y)
        assert (1-x*y) in tuple((1-a) for a in P)
        assert ((1-x).real**2+(1-x).imag**2==4)==(x==-1)
    for n in range(1,7):
        v={(0,1):-1}
        for a,b in product([0,1],range(2,n+2)):v[a,b]=-1
        q=3
        direct=sum(prod(p for (i,j),p in v.items() if c[i]==c[j])
                   for c in product(range(q),repeat=n+2))
        assert direct==q*((q-1)*(q-4)**n-q**n)
    print('direct-edge formula checked for k=1..6')

def radii():
    for k in [9,32,100,1000,10000]:
        def sign(R):return (R+1)**k-R*(R-3)**k
        lo,hi=3,4
        while sign(hi)>0:hi*=2
        while hi-lo>1:
            mid=(lo+hi)//2
            if sign(mid)>0:lo=mid
            else:hi=mid
        assert sign(lo)>0 and sign(hi)<=0
        print('disk candidate k',k,'between integers',lo,hi)
    tests=0
    for p,t in product(P,repeat=2):
        for m in (2,4,13,101):
            for w in (m*5,-m*5,m*(3+4j),m*(4-3j)):
                R=5*m
                den=w-1+p+t
                num=den+(1-p)*(1-t)
                sq=lambda z:z.real*z.real+z.imag*z.imag
                lhs,rhs=sq(num)*(R-3)**2,sq(den)*(R+1)**2
                assert lhs<=rhs and (lhs==rhs)==(p==t==-1 and w==R)
                tests+=1
    print('disk equality tests',tests)

def small_changes():
    # Coefficients of log(1+(1-x)(1-y)z)-log(1+(1-x-y)z)-xy*F(z).
    grid=[F(0),F(1,3),F(1,2),F(1)-F(1,10**30),F(1)-F(1,10**100),F(1)]
    n=0
    for x,y in product(grid,repeat=2):
        a,b=(1-x)*(1-y),1-x-y
        assert a-b==x*y
        for j in range(1,19):
            diff=(-1)**(j+1)*(a**j-b**j)-x*y
            assert j!=1 or diff==0
            assert abs(diff)<= (4*j+2)*(1-x*y)
            n+=1
    print('real logarithm coefficient tests',n)

if __name__=='__main__':
    assert __debug__
    graphs()
    incidence()
    radii()
    small_changes()
    print('All checks passed.')
