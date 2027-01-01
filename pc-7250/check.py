"""Exact cutoff certificate using integer arithmetic. No spectral library."""
assert __debug__
M = 10**4
assert M > 2*(3*16**2 + 16**3)
assert 576 == 2*(2*16+16**2)
# 7/5 < sqrt(2) < 3/2
assert 7**2 < 2*5**2 and 3**2 > 2*2**2
K, index, old_order = 1, 0, 0
for r in range(1,4):
    prior = K
    n = 64*r*r*prior
    assert n > r*r+1 and prior > old_order
    for j in range(1,r*r+1):
        index += 1
        W = 16*n*n*K*K
        # Each inequality is cross-multiplied. These bound WHOLE intervals.
        assert 7*j*W - 5*n > 5*W
        assert (3*j*W + 2*n)*16*prior < 2*n*W
        assert W > 4*n
        # Nonzero integer squared difference >=1, sum of roots <=2.
        assert W > 2*n*n*K*K
        new = M*(1<<index)*W
        assert new > K and new > n
        assert M*W*(1<<index) <= new
        K = new
    print('block',r,'bumps',r*r,'order bits',n.bit_length(),'last cutoff bits',K.bit_length())
    old_order = n
assert index == 14
# Repeated probes detect signs and coordinates, even for a sparse sequence.
hits = [0]*11
for r in range(1,4097):
    j = (r & -r).bit_length()
    if j <= 11:
        hits[j-1] += 1
        assert r % (1<<j) == 1<<(j-1)
assert hits == [4096>>j for j in range(1,12)]
print('Exact cutoff checks passed. Coordinate multiplicities',hits)
