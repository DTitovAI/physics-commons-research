"""Finite consistency checks. These do not establish any polymer input estimate."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

for d in range(3,101):
    p = 1+F(4,d)
    q = 1+F(1,d)
    assert 1 < q < p
    assert F(d,2)*(p-1)-1 == 1
    assert 1+F(d,2)-F(d,2)*p == -1
    assert F(d,2)*q == F(d+1,2)
print("Exponent checks, dimensions 3 through 100: OK")

# The values 0,...,2*N and infinity suffice to test the truncation at N.
# All later endpoints have the same effect as infinity.
samples = 0
for N in range(2,9):
    inf = 2*N+1
    best = 0
    for times in combinations_with_replacement(range(inf+1),6):
        times = (0,) + times
        length = count = 0
        slots = set()
        for t,v in zip(times,times[1:]):
            y = min(v-t,N) if t <= N else 0
            length += y
            block = set(range(t,t+y))
            assert not (slots & block)
            slots.update(block)
            # Independent evaluation of the even-delay indicator sum.
            count += (min(v-t-1,N-1)//2 if t<=N and v>t else 0)
            assert y == (sum(v > t+l for l in range(N)) if t <= N else 0)
        assert count <= length == len(slots) <= 2*N
        assert all(z < 2*N for z in slots)
        best = max(best,length)
        samples += 1
    assert best == 2*N
print("Ordered trajectories including ties and the infinite endpoint:", samples)
print("Maximum truncated sum equals 2*N at each tested N")

# Illustrate the fresh-layer property of a latest-success selection.
# Make the success indicators at different times strongly dependent.
# For each fixed suffix giving selection s, every prefix through s must work.
def choose(bits):
    hits = [(s,i) for s in range(2,5) for i in range(2)
            if sum(bits[s:]) % (i+3) == i+1]
    return max(hits, default=None)

groups = {}
for bits in product((0,1), repeat=8):
    pick = choose(bits)
    if pick is None:
        continue
    s,i = pick
    groups.setdefault((s,i,bits[s:]),set()).add(bits[:s])
assert len(groups) and len({s for s,i,b in groups}) >= 2
for (s,i,b),prefixes in groups.items():
    assert len(prefixes) == 2**s
print("Toy latest-success suffix groups with all prefixes:", len(groups))
for j in range(2,12):
    # The even part of a dyadic block contributes at least 1/4.
    assert sum(F(1,L) for L in range(2**j,2**(j+1),2)) >= F(1,4)
print("Even harmonic blocks 2^2 through 2^11: OK")
