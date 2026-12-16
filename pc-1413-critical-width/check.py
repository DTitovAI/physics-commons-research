"""Exact parity and sign tests. Python 3.9+ standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

# Sites 0--1 form logical vertex 0. Physical cycle 01230.
# EPR on edge 01, CZ|++> on each of 12, 23 and 30.
edges = [(0, 1), (1, 2), (2, 3), (3, 0)]
owners = (0, 0, 1, 2)
parent = tuple(j for e in edges for j in e)
bits = lambda n: product((0, 1), repeat=n)
roots = list(bits(3))
def phase(z):
    a, b, c = z
    return (a*b + b*c + c*a) % 2

def amplitudes(s):
    """Brute-force data bits after imposing ZZ parities on ports."""
    table = {}
    for x in bits(4):
        port = tuple(x[a] ^ b for a, b in zip(parent, s))
        if port[0] != port[1]:
            continue
        z = (x[0], x[2], x[3])
        assert z not in table
        quadratic = sum(port[i]*port[i+1] for i in (2, 4, 6))
        out = port+(x[1],)
        mask = sum(v << i for i, v in enumerate(out))
        table[z] = (quadratic, mask)
    assert len(table) == 8
    return table

def byproduct(s):
    """Root-Z correction from offsets of external edge endpoints."""
    c = (0, s[0] ^ s[1], 0, 0)
    h = [0]*3
    for e in (1, 2, 3):
        i, j = edges[e]
        h[owners[i]] ^= c[j] ^ s[2*e+1]
        h[owners[j]] ^= c[i] ^ s[2*e]
    return tuple(h)

def check():
    parity = [bin(m).count("1") % 2 for m in range(512)]
    linear = [tuple((q >> j) & 1 for j in range(9)) for q in range(512)]
    readout = [tuple(sum(x for x,j in zip(row,parent+(1,)) if owners[j]==i)%2
                     for i in range(3)) for row in linear]
    zcorr = {h: {z: sum(x*y for x,y in zip(h,z)) % 2 for z in roots}
             for h in roots}
    tally = Counter()
    for s in bits(8):
        table = amplitudes(s)
        e = byproduct(s)
        for m in range(512):
            h = tuple(a^b for a,b in zip(e, readout[m]))
            tally[h] += 1
            signs = {(t + parity[m & mask] + phase(z) + zcorr[h][z]) % 2
                     for z,(t,mask) in table.items()}
            assert len(signs) == 1
    records = sum(tally.values())
    # Squared-modulus factors: 4 data, 1 EPR, 3 external graph pairs,
    # 9 X projections. There are 8 orthogonal root assignments.
    total = F(records * 8, 2**(4+1+6+9))
    assert total == 1 and records == 2**17
    assert len(tally) == 8 and set(tally.values()) == {2**14}
    print("cycle -> triangle, all records:", records, "root amplitudes:", 8*records)
    print("exact total mass:", total, "nontrivial corrections:", records-tally[(0,0,0)])

if __name__ == "__main__":
    check()
