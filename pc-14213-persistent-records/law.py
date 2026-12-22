"""Exact integer checks on the arbitrary-coupling construction, assertions enabled."""
from itertools import combinations, product
from fractions import Fraction as Q
assert __debug__
def test(m,weights):
    n=2**m
    den=2*n*sum(a*a for a in weights)
    def bit(h,j):
        return (h>>(m-j))&1
    def sign(h,k):
        x=2*h+k
        return (-1)**bin(x&(x>>1)).count("1")
    def value(h,r,k):
        return sign(h,k)*weights[h^r]
    labels=list(range(n))
    coords=list(product(labels,range(2)))
    W=[[value(h,r,k) for r,k in coords] for h in labels]
    def norm(hs):
        return sum(sum(W[h][i] for h in hs)**2 for i in range(len(coords)))
    assert sum(norm([h]) for h in labels)==norm(labels)==den
    for j in range(1,m+1):
        group=2**(m-j)
        V=[[sum(W[h][i] for h in range(p*group,(p+1)*group)) for i in range(2*n)]
           for p in range(2**j)]
        for a in range(0,len(V),2):
            for b in range(1,len(V),2):
                for left in range(0,n,2*group):
                    assert sum(V[a][i]*V[b][i] for i in range(2*left,2*left+4*group))==0
        marginal=2*n*sum(weights[h]**2 for h in labels if bit(h,j))
        iso=sum(sum(W[h][i] for h in labels if bit(h,j)!=bit(r,j))**2
                for i,(r,k) in enumerate(coords))
        seq=sum(V[p][i]**2 for i,(r,k) in enumerate(coords)
                for p in range(len(V)) if p%2!=bit(r,j))
        assert marginal==iso==seq
    def discrepancy(selected):
        x=0
        for i,(r,k) in enumerate(coords):
            a=[W[h][i] for h in selected[k]]
            x+=sum(a)**2-sum(b*b for b in a)
        return Q(x,den)
    event=[[h for h in labels if sign(h,k)>0] for k in [0,1]]
    B=Q(sum(a*b for a,b in combinations(weights,2)),sum(a*a for a in weights))
    d=discrepancy(event)
    assert d==(Q(1,2)+Q(1,2**((m+1)//2)))*B
    if m<=2:
        assert d==max(abs(discrepancy([[h for h in labels if mask>>(2*h+k)&1] for k in [0,1]]))
                      for mask in range(2**(2*n)))
    return d
for m in range(1,7):
    n=2**m
    for weights in ([1]+[0]*(n-1),[1]*n,[((x*x+3*x+1)%7) for x in range(n)],list(range(n))):
        d=test(m,weights)
    print("m =",m," last test discrepancy =",d)
print("24 exact laws passed, including sectorwise prefix orthogonality, both error tests and sign-event discrepancy.")
