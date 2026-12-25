"""Finite checks for affine supports, sampling and the high-budget window."""
from fractions import Fraction as Q
from itertools import product
from math import comb, exp, factorial, fsum, log, log1p, sqrt

def affine_flats():
    # All affine subspaces of F_2^4 by repeated doubling.
    todo=[frozenset([i]) for i in range(16)]
    seen=set(todo)
    while todo:
        a=todo.pop()
        for v in range(1,16):
            b=a.union(i^v for i in a)
            if b not in seen:
                seen.add(b)
                todo.append(b)
    return seen

def witness():
    equal=[]
    flats=affine_flats()
    for a in flats:
        c=int(0 in a)
        d=sum(i>=8 for i in a)
        # (c+d/sqrt(8))^2 <= len(a), squared after removing rational part.
        left=8*(len(a)-c*c)-d*d
        assert left>=0 and left**2>=32*c*c*d*d
        if left**2==32*c*c*d*d:
            equal.append(a)
    assert set(equal)=={frozenset([0]),frozenset(range(8,16))}
    print('affine flats',len(flats),'saturating supports',len(equal))

def mass_ball(m,s,R):
    # Center with s zero flags. Flip i ones to zero and j zeros to one.
    return sum(comb(m-s,i)*comb(s,j)*3**(s+i-j)
               for i in range(min(m-s,R)+1) for j in range(min(s,R-i)+1))

def direct(m,R,k):
    allx=range(2**m)
    p={x:Q(3**(m-bin(x).count('1')),4**m) for x in allx}
    assert sum(p.values())==1
    balls={x:sum(p[y] for y in allx if bin(x^y).count('1')<=R) for x in allx}
    first=total=Q(0)
    for seq in product(allx,repeat=k):
        prob=Q(1)
        for x in seq:prob*=p[x]
        if all(bin(seq[0]^v).count('1')>R for v in seq[1:]):
            first+=prob
        total+=prob*sum(seq.count(x)**2 for x in set(seq))
    theory=Q(0)
    for x in allx:
        s=m-bin(x).count('1')
        assert balls[x]==Q(mass_ball(m,s,R),4**m)
        theory+=p[x]*(1-balls[x])**(k-1)
    assert first==theory and total==k+k*(k-1)*Q(5,8)**m
    print('m,R,k',m,R,k,'singleton isolated probability',first,'expected squared-count sum',total)

def typical(m,R):
    # delta=1/10, exact ceiling, logarithms for the display only.
    k=(100*8**m+5**m-1)//(5**m)
    return fsum(comb(m,s)*3**s/4**m *
                exp((k-1)*log1p(-mass_ball(m,s,R)/4**m)) for s in range(m+1))

def leading(m,R):
    # Expectation for a singleton isolated draw in layer R+1, x=0.
    s=R+1
    scale=factorial(R)*(log(m)+log(log(m)))/3**(2*R+1)
    # k differs from 4^m * scale/m^R by less than one. At m>=1000 the
    # correction from rounding and the quadratic log term is negligible.
    return (comb(m,s)/m**R)*scale*3**s*exp(-scale*(mass_ball(m,s,R)/m**R))

witness()
for case in [(2,1,3),(3,1,4),(4,2,3)]:direct(*case)
for m in (60,150,300,500):
    print('m=%d, R=2, delta=0.1, isolated first draw %.10f'%(m,typical(m,2)))
assert typical(500,2)>.95
for R in (1,2,3):
    limit=1/((R+1)*3**R)
    values=[leading(m,R) for m in (1000,10**6,10**24,10**100)]
    print('R=%d, normalized layer estimates'%R, ['%.6g'%(x/limit) for x in values])
    assert abs(values[-1]/limit-1)<.03
print('PASS: internal finite checks')
