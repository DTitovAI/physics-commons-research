"""Check exceptional incidences and divisor inversion without fixed-divisor algebra."""
from fractions import Fraction as Q
from itertools import product

def period(f,a,N):
    z = a
    for j in range(1,N+1):
        z = f(z)
        if z==a:
            return j
    return None

def invert(z):
    counts = {}
    for n in range(1,len(z)+1):
        r = z[n]-sum(j*v for j,v in counts.items() if n%j==0)
        assert r>=0 and r%n==0
        counts[n] = r//n
    return counts

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without optimization")
    total = 0
    for a in product(range(3),repeat=6):
        # Distinct cycles may have the same period.
        z = {n:sum(j*u for j,u in enumerate(a,1) if n%j==0)
             for n in range(1,41)}
        assert list(invert(z).values()) == list(a)+[0]*34
        total += 1
    print("Exact-period inversion checks",total,"cycle patterns.")
    # A second critical point joins the same period-two cycle at b=2.
    observed = []
    for b in [Q(1),Q(2)]:
        def f(x):
            return 1-(1+b)*x*x+b*x*x*x
        c = 2*(1+b)/(3*b)
        assert f(0)==1 and f(1)==0
        assert period(f,c,4)==(2 if b==2 else None)
        assert c!=0
        cycles = {frozenset([Q(0),Q(1)])}
        if period(f,c,4):
            cycles.add(frozenset([c,f(c)]))
        z = {n:1+sum(len(C) for C in cycles if n%len(C)==0) for n in range(1,5)}
        observed.append((z,int(period(f,c,4) is not None)+1))
    assert observed[0][0]==observed[1][0]=={1:1,2:3,3:1,4:3}
    assert observed[0][1]==1 and observed[1][1]==2
    print("Cubic collision detected. One cycle, two distinct critical points at b=2.")
    # A constant product on a complex fiber need not make factors constant.
    for i in range(1,10):
        x = Q(i,10)
        assert x*(1/x)==1
    print("Varying nonzero factors allowed.")
