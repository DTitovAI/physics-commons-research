"""Finite exact tests. Use Python 3.9 or later with assertions enabled."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import comb

def c(a,b):
    return a*b/(a+b)

def local():
    # exp(u-field), exp(v-field), z. Field signs can differ.
    vals=[F(1,4),F(1,2),F(2,3),F(1),F(3,2),F(2),F(4)]
    zs=[F(1,10),F(1,2),F(3,4),F(1)]
    n=equal=lost=0
    for u,v,z in product(vals,vals,zs):
        a,b=u*v,u/v
        # The aligned values are bottom 0 and top t. The broken ones
        # can occur in either order. Check all possible four jumps.
        q=[a,1/a]
        e=[(B*(A/(A+z*B))**2) for A in q for B in (b,1/b)]
        for t in range(1,5):
            for i,j in product(range(t+1),repeat=2):
                rhs=c(b,1/b)*(i-j)**2
                terms=[coef*(f-g)**2 for coef,(f,g) in zip(e,[(t,i),(t,j),(0,i),(0,j)])]
                assert sum(terms)>=rhs
                assert sum(terms)>rhs or i==j or z==1
                equal+=int(i!=j and sum(terms)==rhs)
                lost+=int(sum(terms[1:])<rhs)
                n+=1
    assert equal>0 and lost>0
    print('Ordered four-state tests:',n,'positive equalities:',equal,
          'failures if first jump deleted:',lost)

def signed_exterior():
    n=0
    vals=[F(1,3),F(1,2),F(1),F(2),F(3)]
    for w,x,b,d in product(vals,repeat=4):
        A,B=c(w*b,x*d),c(w/b,x/d)
        C=max(b+1/b,d+1/d)/2
        assert 4*c(A,B)>=2*c(w,x)/C
        for u,v in product(range(-2,3),repeat=2):
            assert A*(u+v)**2+B*(u-v)**2>=4*c(A,B)*u*u
            n+=1
    print('Exterior two-layer inequalities:',n)

def clique():
    n=0
    for size in range(1,8):
        for odds in combinations_with_replacement([1,2,3,5],size):
            # odds_i = exp(2 h_i). Polynomial for all level sums.
            a=[F(1)]
            for r in odds:
                a=[v/r for v in a]+[F(0)]
                for i in range(len(a)-1,0,-1):
                    a[i]+=r*r*a[i-1]
            level=[(a[i]+a[size-i])/(2*comb(size,i)) for i in range(size+1)]
            assert level==level[::-1]
            assert all(level[k+1]>=level[k] for k in range(size//2,size))
            n+=1
    print('Complete-component level tests:',n)

def gap_at_least(n,edges,l):
    # Exact inertia of the odd block of E - l N. The graph is
    # ferromagnetic. A nonconstant increasing odd gap mode exists.
    states=list(product((-1,1),repeat=n))
    def weight(s):
        q=F(1)
        for i,j,x in edges:
            q*=F(x)**(s[i]*s[j])
        return q
    w=list(map(weight,states))
    m=1<<(n-1)
    A=[[F(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        A[i][i]-=l*w[i]
        for k in range(n):
            j=i^(1<<k)
            z=c(w[i],w[j])
            A[i][i]+=z
            if j<m:A[i][j]-=z
            else:A[i][2*m-1-j]+=z
    assert all(A[i][j]==A[j][i] for i in range(m) for j in range(m))
    for i in range(m):
        x=A[i][i]
        if x<0:return False
        if x==0:
            if any(A[i][i+1:]):return False
            continue
        for j in range(i+1,m):
            for k in range(i+1,m): A[j][k]-=A[j][i]*A[k][i]/x
    return True

def brackets():
    # x in an edge triple represents exp(J).
    tri=[(0,2,3),(1,2,2),(2,3,2),(2,4,3),(3,4,2)]
    clique4=[(i,j,2) for i in range(2,6) for j in range(2,i)]
    sym=clique4+[(i,j,j-1) for i in (0,1) for j in range(2,6)]
    mixed=[(0,2,50),(1,2,45),(0,3,2),(1,3,3),(2,3,2)]
    for n,edges in [(5,tri),(6,sym),(4,mixed)]:
        bins=[]
        for strength in (1,2,3,6):
            lo,hi=0,10**7
            while hi-lo>1:
                mid=(lo+hi)//2
                if gap_at_least(n,edges+[(0,1,strength)],F(mid,10**7)):lo=mid
                else:hi=mid
            bins.append((lo,hi))
        assert all(x[0]>y[1] for x,y in zip(bins,bins[1:]))
        print('Gap bins times 10^7 at exp(t)=1,2,3,6:',bins)
    # Mixed case with two unequal contacts. The actual exterior gap
    # is 1 - tanh(log 2) = 2/5. Test the smaller root by its polynomial.
    a=F(2,5)
    q=F(50,45)*F(3,2)
    C=(q+1/q)/2
    def wt(s):return F(2)**(s[0]*s[1])
    aligned=broken=F(0)
    for s in product((-1,1),repeat=2):
        u,v=F(50)**s[0]*F(2)**s[1],F(45)**s[0]*F(3)**s[1]
        aligned+=wt(s)*(u*v+1/(u*v))
        broken+=wt(s)*(u/v+v/u)
    h=2*broken/(aligned+broken)
    assert h<(1+a)/2 and h*h-(1+a)*h+a/(C*C)>0
    print('Mixed all-strength test: 1-r =',h,'below smaller root')

def obstruction():
    r=F(3,5)
    assert 2*r*r/(1+r*r)>r*r
    assert gap_at_least(4,[(0,2,2),(1,3,2)],1-r)
    assert not gap_at_least(3,[(0,1,2),(0,2,2)],1-r)
    print('Opposite-sign star after switching fails automatic domination')

if __name__=='__main__':
    local()
    signed_exterior()
    clique()
    brackets()
    obstruction()
