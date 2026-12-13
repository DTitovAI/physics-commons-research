"""Discrete geometry and exponent checks. No fitted parameters or chain simulations."""
from fractions import Fraction as F

def geometries():
    tests = 0
    for n in range(2,58):
        for x in {0,n//3,n//2,n-1}:
            for r in {2,3,n-1,max(1,n//2)}:
                left,right = max(0,x-r//2),min(n-1,x+r//2)
                cells = {}
                for i in range(n):
                    for j in range(i+1,n):
                        if not (left<=i<=right or left<=j<=right):
                            continue
                        L = 1<<((j-i).bit_length()-1)
                        a,b = i//L,j//L
                        assert b-a in (1,2) and L<=j-i<2*L
                        assert j-a*L < 3*L
                        cells.setdefault(L,set()).add((a,b))
                        tests += 1
                for L,blocks in cells.items():
                    assert len(blocks) <= 4*((r+1)//L+2)
    return tests

def powers():
    for i in range(1,100):
        alpha = F(200+i,100)
        eta = (alpha-2)/2
        delta = min(F(1,8),eta/8)
        v = F(2)
        while v>=1+delta:
            assert v/2+F(1,4)<=v-delta
            assert v-eta/4<=v-2*delta
            v -= delta/2
        assert v-delta<1
        gamma = (1+2/alpha)/2
        assert 2/alpha < gamma < 1
        assert alpha*gamma-2 == eta > 0
        # Cost at L=D from either side and the powers of L after grouping.
        assert 1+(2-alpha) == 2+1-alpha == 3-alpha
        assert 2-alpha < 0 < 3-alpha
    print("All 99 rational exponents from 2.01 to 2.99 passed.")

def grouping():
    for b in [1,2,4,8,16,32]:
        for k in range(1,10):
            B = b*(2**k)
            scales = [b*2**j for j in range(k)]
            assert sum(B//L for L in scales) < 2*B//b
            for L in scales:
                last_start = B-L
                assert last_start+3*L<=2*B
    print("Coarse-cell count and support checks passed.")

if __name__ == '__main__':
    print("Touched edge instances tested:",geometries())
    powers()
    grouping()
