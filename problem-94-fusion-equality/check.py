"""Exact independent calculation over cyclotomic rings of orders 3 and 5."""
from itertools import combinations_with_replacement, permutations
from fractions import Fraction as F
from collections import Counter
from math import factorial, prod
if not __debug__:
    raise RuntimeError('assertions required')

def check(p):
    def red(x):
        return tuple(t-x[-1] for t in x[:-1])
    def w(k=0):
        return red([int(j==k%p) for j in range(p)])
    def add(*a):
        return tuple(map(sum,zip(*a)))
    def neg(a):return tuple(-i for i in a)
    def mul(a,b):
        t=[0]*p
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                t[(i+j)%p]+=x*y
        return red(t)
    def star(a):return red([a[0],0]+list(reversed(a[1:])))
    def n2(a):return mul(a,star(a))
    def rat(a):
        assert not any(a[1:])
        return a[0]
    z=neg(w())
    zero=add(z,w())
    if p==3:
        # Each signal uses a common scale per row. The last column
        # has an additional sqrt(2) on all its nonzero entries.
        rows=[(w(),w(i),w(),w(i),w(-i)) for i in range(3)]
        rows+=[(w(),d,z,neg(d),zero) for d in (w(),z)]
        den=[6,6,6,4,4]
        extra=2
    else:
        # First and second signals use Fourier frequencies +/-1 and +/-2.
        rows=[tuple(w(k*i) for k in (1,-1,2,-2,0)) for i in range(5)]
        den=[5]*5
        extra=1
    for a in range(5):
        for b in range(5):
            vals=[mul(row[a],star(row[b])) for row in rows]
            gram=tuple(sum(F(v,d) for v,d in zip(c,den)) for c in zip(*vals))
            assert rat(gram)*(extra if a==4 else 1)==int(a==b)
    def pair(u,v):return add(mul(u[0],v[1]),neg(mul(u[1],v[0])))
    def wedge(x,k):
        return [mul(x[i][4],pair(x[j][k:k+2],x[l][k:k+2]))
                for i,j,l in ((0,1,2),(1,2,0),(2,0,1))]
    detclasses=Counter()
    successes=Counter()
    masses=Counter()
    total=F(0)
    for h in combinations_with_replacement(range(5),3):
        x=[rows[i] for i in h]
        f=prod(factorial(v) for v in Counter(h).values())
        factor=F(extra,4*f*prod(den[i] for i in h))
        def permanent(a,b):
            return add(*(mul(mul(x[i][a],x[j][2+b]),x[l][4])
                         for i,j,l in permutations(range(3))))
        a,b,c,d=(permanent(i,j) for i in range(2) for j in range(2))
        u,v=wedge(x,0),wedge(x,2)
        diag=add(*(mul(i,j) for i,j in zip(u,v)))
        determinant=pair((a,b),(c,d))
        assert determinant==add(mul(add(*u),add(*v)),neg(diag),neg(diag))
        if p==5:
            detclasses[(len(set(h)),rat(n2(determinant)))]+=1
        l=add(n2(a),n2(b))
        r=add(n2(c),n2(d))
        total+=factor*rat(add(l,r))
        if l!=zero and l==r and add(mul(a,star(c)),mul(b,star(d)))==zero:
            key=sum(i<3 for i in h) if p==3 else len(set(h))
            successes[key]+=1
            masses[key]+=factor*rat(add(l,r))
    assert total==1
    print('order',p,'total',total,'qualifying',dict(successes),'mass',dict(masses))
    if p==3:
        assert masses=={1:F(1,8),2:F(1,4),3:F(5,24)}
        assert sum(masses.values())==F(7,12)
    else:
        print('DFT5, (distinct rows, squared raw determinant) -> count',dict(detclasses))
        assert detclasses=={(1,0):5,(2,80):20,(3,45):10}
        assert F(49,125)>F(7,12)**2  # squared relaxed value
        print('DFT5 relaxed = 7 sqrt(5)/25, true success =',sum(masses.values()))

if __name__=='__main__':
    check(3)
    check(5)
