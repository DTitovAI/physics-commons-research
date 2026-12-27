"""Two unlinked time slices enumerated independently of any dynamics."""
from itertools import combinations


def lengths(a,Q):
    return [(y-x)%Q for x,y in zip(a,a[1:]+a[:1])]


for k,Q in [(3,17),(4,19),(5,21),(6,22)]:
    seen,cutoffs,contained,initial = 0,0,0,0
    # Rotate so the k A vertices precede all k B vertices, starting at 0.
    # This is possible for any two disjoint unlinked polygons.
    for t in combinations(range(1,Q),2*k-1):
        A = (0,)+t[:k-1]
        B = t[k-1:]
        a = lengths(A,Q)
        c = lengths(B,Q)
        seen += 1
        for b in range(1,(Q-1)//k+1):
            r = sum(w<b for w in a)
            q = sum(w<b for w in c)
            if r>=k-2 or q<=r:
                continue
            cutoffs += 1
            assert c[-1]>=b  # a later short sector cannot enclose A
            # The only A gap meeting an interior B gap is the last.
            if a[-1]<=b:
                contained += 1
                initial += int(a[-1]==b and r==0)
                assert all(v<b for v in c[:-1])
                assert q==k-1 and q-r>=2
    print("k",k,"Q",Q,"pairs",seen,"admissible thresholds",cutoffs,"nested",contained,"initial nested",initial)
# Explicit overshoots at larger denominators, including an initial width tie.
for k in range(3,15):
    Q = 4*k*k
    b = 2*k
    A = tuple([3*k*i for i in range(k-1)]+[Q-b])
    B = tuple(range(Q-b+1,Q-b+1+k))
    assert min(lengths(A,Q))==b and max(A)<min(B)
    assert sum(w<b for w in lengths(B,Q))==k-1
print("Overshoot control through k=14: a nested jump requires multiple marks.")
