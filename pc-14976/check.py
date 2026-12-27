"""Exhaust all sign faces through dimension ten, including ties."""
from itertools import product

def count(signs):
    return sum((1+s)*(2**i) for i,s in enumerate(signs))

tests = 0
for n in range(1,12):
    for signs in product((-1,0,1),repeat=n):
        if not any(signs):
            continue
        opposite = tuple(-s for s in signs)
        j = max(i for i,s in enumerate(signs) if s)
        diff = count(signs)-count(opposite)
        assert diff*signs[j] >= 2
        assert count(signs)+count(opposite)==2*(2**n-1)
        tests += 1
# Equal multiplicities would lose opposite directions.
assert sum(1+s for s in (1,-1))==sum(1+s for s in (-1,1))
assert count((1,-1)) != count((-1,1))
print('Nonzero ternary patterns:',tests)
print('Antipodal counts separate on all tested faces. Equal-weight control fails as expected.')
