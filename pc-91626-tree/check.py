"""Exact finite checks. Run python3 check.py with assertions enabled."""
from fractions import Fraction as F
from itertools import product
from math import comb

assert __debug__

def check_taper(n, q):
    c = 1 / sum(q**j for j in range(0, n+1, 2))
    phi = [c*sum(q**j for j in range(i, n+1, 2)) for i in range(2*n+3)]
    assert phi[0] == 1
    assert phi[1] == (q if n % 2 else q*(1-c*q**n))
    H = [[phi[i+j]-phi[i+j+2] for j in range(n+1)] for i in range(n+1)]
    assert sum(H[i][i] for i in range(n+1)) == 1
    for i,j in product(range(n+1),repeat=2):
        assert H[i][j] == (c*q**(i+j) if i+j<=n else 0)
        assert sum(H[i+t][j+t] for t in range(n+1-max(i,j))) == phi[i+j]
    m = 1 << n.bit_length()
    boxes = set()
    s = m
    while s>1:
        h = s//2
        for u in range(0,m,s):
            for i in range(u+h,min(n+1,u+s)):
                for j in range(u,min(n+1,u+h)):
                    assert (i,n-j) not in boxes
                    boxes.add((i,n-j))
                    assert c*q**(i+n-j)<=c*q**(n+1)
        s = h
    assert boxes == {(i,j) for i,j in product(range(n+1),repeat=2) if i+j>n}
    assert len(boxes)==comb(n+1,2)
    return phi, c*q**(n+1)*(m//2)*n.bit_length()

def positive(M):
    m = [r[:] for r in M]
    for i in range(len(m)):
        assert m[i][i]>0
        for j in range(i+1,len(m)):
            if not m[j][i]:
                continue
            b=m[j][i]/m[i][i]
            for k in range(i+1,len(m)):
                m[j][k]-=b*m[i][k]

def tree_example():
    # A local kernel with diagonal one, edge value 3/8, other entries zero.
    # On the radius-three ball it is positive. On the whole tree it is not.
    V=[()]
    for j in range(3):
        V += [w+(i,) for w in V if len(w)==j for i in range(3) if not w or i!=w[-1]]
    def prod(x,y):
        while x and y and x[0]==y[0]:
            x,y=x[1:],y[1:]
        return x[::-1]+y
    words=[[prod(x,y) for y in V] for x in V]
    t=F(3,8)
    def f(w):return F(1) if not w else t if len(w)==1 else F(0)
    positive([[f(w) for w in row] for row in words])
    phi,E=check_taper(3,F(1,2))
    def g(w):return (phi[len(w)]*f(w)+8*E*(not w))/(1+8*E)
    positive([[g(w) for w in row] for row in words])
    assert 3*t*phi[1]/(1+8*E)<1
    for row in words:
        for w in row:
            par={i for i in range(3) if w.count(i)%2}
            if not par:assert g(w)==int(not w)
            if len(par)==1:assert g(w)==(t*phi[1]/(1+8*E) if len(w)==1 else 0)
    print("local example, ball size and repaired edge:",len(V),g((0,)))

def signed_examples():
    # Support 1 has H=[[1,a],[a,0]] and phi=(1,a,0,...).
    count=0
    for p in range(101):
        s=F(p,250)
        a=s/(1-s*s)
        eta=s*s/(1-s*s)
        assert eta*(1+eta)==a*a and eta<=F(1,4)
        phi=[F(1),a]+[F(0)]*16
        for k in range(9):
            assert phi[k]**2<=(1+2*eta)*(phi[2*k]+2*eta)
            assert phi[2*k]>=phi[k]**2-5*eta
            assert phi[2*k]>=1-2*k*(1-a+4*eta)
        count+=1
    print("rational signed Hankel examples:",count)

for n in range(1,34):
    for q in (F(1,4),F(2,3),F(7,8)):
        check_taper(n,q)
print("exact tapers and deleted-triangle partitions:",33*3)
tree_example()
signed_examples()

