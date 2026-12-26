"""Finite exact tests for PC-14355. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product, permutations
from math import comb

def geometry():
    centers = [(j,j*j) for j in range(10)]
    a = F(1,10**8)
    assert (F(2,5)+F(1,5))**2 < F(1,2)
    assert F(4,5)**2 > F(1,2) and F(2,5)+F(1,5) > F(1,2)
    assert F(82,2000)+a/2000 < F(1,12) < F(1,2)-F(2,5)
    for x,y in centers:
        assert x*x+y*y <= 82**2
    for (x,y),(r,s) in permutations(centers,2):
        assert 1 <= (x-r)**2+(y-s)**2 <= 82**2
    areas = []
    for (x,y),(r,s),(t,u) in permutations(centers,3):
        areas.append(abs((r-x)*(u-y)-(s-y)*(t-x)))
    assert min(areas) >= 1
    assert 2*a < F(1,82)
    assert F(1,82**2)-8*a/(1-2*a) > F(1,8000)
    contraction = 16*a*8000/(1-2*a)
    assert contraction < F(1,2)
    print("Ordered triples:", len(areas), "minimum doubled area:", min(areas))
    print("Contraction bound:", contraction)

def parity():
    # A, B and interruptions. Keep all signs and let the interruptions
    # cost exactly two. All actual corrections are nonnegative.
    count = 0
    for n in range(1,17):
        # Keep the length, last sign, cost and interruption count.
        rows = {(0,0,0):1}
        for i in range(n):
            nxt = {}
            for (last,cost,stops),num in rows.items():
                for step in (-1,1,2):
                    if step != 2 and step == last:
                        continue
                    key = (step,cost+step,stops+int(step==2))
                    nxt[key] = nxt.get(key,0)+num*(4 if step!=2 else 1)
            rows = nxt
        neg = 0
        for (last,cost,stops),num in rows.items():
            assert cost >= stops-1
            if cost < 0:
                assert n%2 and stops == 0 and cost == -1 and last == -1
                neg += num
            if stops == n:
                assert cost > 0
        assert neg == (4**n if n%2 else 0)
        count += sum(rows.values())
    print("Admissible records through length 16, interruptions collapsed:", count)

def tuning():
    for m0,q,eps in product((F(3,2),F(7,4),F(2)),(F(0),F(1,9),F(1,8)),
                            (F(1,1000),F(1,32),F(1,5))):
        L = (2*m0-2)/(1-eps-2*q)
        m = m0+q*L
        assert 0 < m and 2*m == 2 + (1-eps)*L < 2+L
    # Exact finite illustration of the entropy comparison.
    # For epsilon=1/32, M=2**20, raising exp(b_epsilon) to
    # the 32nd power removes all fractional powers.
    M = 2**20
    assert 2**32 * 32**32 * M < 4**32 * 31**31
    for n in range(1,257):
        assert sum(comb(n,j)*2**(n-j)*M**j for j in range(n//32+1)) < 4**n
    print("27 threshold substitutions and 256 sample word-count checks passed.")
    print("The illustrative cover size is not used in the theorem.")

if __name__ == "__main__":
    geometry()
    parity()
    tuning()
