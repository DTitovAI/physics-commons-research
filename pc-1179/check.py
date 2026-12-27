"""Exact small-graph checks of (1), (9), (10), (11). Python 3.9+."""
from fractions import Fraction as F
from itertools import product
from math import comb

def enumerate_events(M, S, p, k, block):
    # Column 0 is the input, columns 1 and 2 are the two fixed test columns.
    sums = [0] * 7
    a, b = p.numerator, p.denominator
    weights = [a**j * (b-a)**(S*M-j) for j in range(S*M+1)]
    degree = [bin(row).count("1") for row in range(1 << M)]
    for rows in product(range(1 << M), repeat=S):
        w = weights[sum(degree[row] for row in rows)]
        def private(i):
            row = rows[i]
            return (degree[row] == k and not (row & ~block)
                    and all(not (row & other) for j, other in enumerate(rows) if j != i))
        def clean(j):
            single = 1 << j
            return single in rows and all(row == single or not row & single for row in rows)
        empty = not any(row & 1 for row in rows)
        h0, h1, c1, c2 = private(0), private(1), clean(1), clean(2)
        for j, event in enumerate((True, empty, h0, h0 and h1, c1, c1 and c2, empty and h0)):
            if event:
                sums[j] += w
    return [F(x,b**(M*S)) for x in sums]

def test(M, S, p, k, block):
    n = bin(block).count("1")
    assert block & 1 == 0 and n >= k and S >= 2 and M >= 3
    q = 1-p
    u = comb(n,k)*p**k*q**(M-k+k*(S-1))
    uu = u**2*F(comb(n-k,k),comb(n,k))/q**(2*k)
    d = p*q**(M-1)
    w = q*q
    v = (q+d)**S-q**S
    vv = (w+2*d)**S-2*(w+d)**S+w**S
    actual = enumerate_events(M,S,p,k,block)
    assert actual == [1,q**S,u,uu,v,vv,u*q**(S-1)], actual
    # Negative controls. The empty-column event is not independent of a star.
    assert actual[6] != u*q**S
    if n >= 2*k:
        assert actual[3] != uu*q**(2*k)  # omitted exclusion correction
    assert actual[4] != (q+d)**S  # forgot to exclude empty columns
    print('M',M,'S',S,'p',p,'n',n,'k',k,'graphs',2**(M*S),'PASS')
    return 2**(M*S)

if __name__ == '__main__':
    assert __debug__
    # The last auxiliary case takes four eligible columns to test two degree-two rows.
    cases = [(4,3,F(1,3),1,0b1100), (4,4,F(2,5),2,0b1100),
             (6,2,F(1,4),1,0b000110), (8,2,F(1,5),2,0b11110000)]
    print('All weighted graph enumerations:',sum(test(*case) for case in cases))
