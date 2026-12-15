"""Independent small direct coordinate expansion. No Wick recursion."""
from fractions import Fraction as F
from itertools import product, combinations, combinations_with_replacement
from functools import lru_cache
from math import prod


def expect(ok):
    if not ok:
        raise ArithmeticError('failed direct test')


def run(n):
    @lru_cache(None)
    def moment(edges):
        deg = [0]*6
        for a,b in edges:
            deg[a]+=1
            deg[b]+=1
        if any(d%2 for d in deg):
            return F(0)
        divisor = prod(prod(range(n,n+d,2)) for d in deg)
        num=0
        for s in product(range(n),repeat=len(edges)):
            L = [0]*(6*n)
            for (a,b),k in zip(edges,s):
                L[n*a+k]+=1
                L[n*b+k]+=1
            if any(i%2 for i in L):
                continue
            num+=prod(prod(range(1,d,2)) for d in L if d)
        return F(num,divisor)

    def M(*blocks):
        return moment(tuple(sorted(h for block in blocks for h in block)))

    def coefficient(a,b,r):
        z=F(0)
        for labels in product((False,True),repeat=len(r)):
            s=tuple(e for e,l in zip(r,labels) if l)
            t=tuple(e for e,l in zip(r,labels) if not l)
            z+=M(a,b,s)*M(t)-M(a,s)*M(b,t)
        return z

    a,b=((0,1),)*2,((2,3),)*2
    u=F(1,n)
    delta=F(3,n+2)-u
    cases=[
        (((0,1),(1,2),(2,3),(0,3)), u),
        (((0,2),(1,2),(1,3),(0,3)), F(n-2,n*(n-1)*(n+2))),
        (((0,2),(0,2),(1,3),(1,3)), F(2,(n-1)*(n+2))),
        (a+b,0)
    ]
    for r,c in cases:
        actual=coefficient(a,b,r)
        expect(actual == u*u*delta*delta*c)
        print("dimension",n,"edges",r,"coefficient",actual)
    for j in range(4):
        for r in combinations_with_replacement(combinations(range(4),2),j):
            expect(coefficient(a,b,r)==0)
    # Two differently coloured three-edge paths between the same endpoints.
    g=((0,1),(1,2),(2,3))
    h=((0,4),(4,5),(3,5))
    expect(coefficient(g,h,())==F(1,n**5))
    # A triple copy on the only odd edge of the interaction.
    r=((0,1),)*3
    expect(coefficient(((0,1),),a,r)>0)
    print("early zeros, six-site circuit and triple bundle passed")


if __name__=='__main__':
    for dim in (3,4,5):
        run(dim)
