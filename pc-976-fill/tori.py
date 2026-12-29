"""Torus control. Four Fourier shifts, squared masses in units pi^2."""
from fractions import Fraction as Q
from itertools import product

def arf(a,b):
    return (1-a)*(1-b)  # 1 = antiperiodic, 0 = periodic

def first(a,b,L,M):
    return sorted((Q(2*i+a,2)/L)**2+(Q(2*j+b,2)/M)**2
                  for i,j in product(range(-4,5),repeat=2))[:2]
def check(L,M,z):
    shifts=[i for i in product(range(2),repeat=2) if not arf(*i)]
    rates=[first(*i,L,M) for i in shifts]
    for (a,b),pair in zip(shifts,rates):
        assert pair==[Q(a,4*L*L)+Q(b,4*M*M)]*2
    # Each squared alpha is one nonnegative branch per Fourier mode.
    # Each squared d has both spin components per frequency.
    signed=[q[0]+z*z for q in rates]
    twice=[2*q[0]+z*z for q in rates]
    cap=min(max(signed),min(twice))
    assert cap == z*z+Q(1,2*max(L,M)**2)
    assert min(signed)<=cap<=max(signed)
    return [(i, str(q*(L*M)**2)) for i,q in zip(shifts,signed)], str(cap*(L*M)**2)

if __name__=='__main__':
    for z in (0,Q(1,4)):
        print('a=1 b=2 lambda=', z,'squared masses / pi^2', check(1,2,z))
    tests=list(product(range(1,8),range(1,8),[Q(-1,2),0,Q(1,4),Q(3,4)]))
    for p in tests: check(*p)
    print('Exact tori checked',len(tests))
    for g in range(1,7):
        n=sum(sum(arf(*x) for x in t)%2==0 for t in product(list(product(range(2),repeat=2)),repeat=g))
        assert n==2**(g-1)*(2**g+1)
        print('genus',g,'bounding',n)
