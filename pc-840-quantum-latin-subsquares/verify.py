"""Exact, dependency-free checks of the two applications and a tight rank control."""
from fractions import Fraction
from itertools import combinations, product
from collections import Counter
import json


def printed_pair(n):
    # Compact cyclic starters from the incomplete squares in Han et al., Thm 3.7.
    # A tag F denotes a column of the three-dimensional Fourier matrix (Eq. 9).
    starters = {
        10: ([0, 7, 8, 9, 1, 3, 5], [2, 4, 6], [1, 2, 3]),
        11: ([0, 8, 1, 9, 7, 2, 10, 3], [5, 4, 6], [6, 2, 1]),
    }
    cycle, right, bottom = starters[n]
    k = n - 3

    def exterior(i, j):
        if i < k and j < k:
            symbol = cycle[(j - i) % k]
            return symbol if symbol >= k else (symbol + i) % k
        if i < k:
            return (right[j - k] + i) % k
        return (bottom[i - k] + j) % k

    first, second = {}, {}
    for i, j in product(range(n), repeat=2):
        if min(i, j) < k:
            first[i, j] = ("E", exterior(i, j))
            second[i, j] = ("E", exterior(j, i))
        else:
            first[i, j] = ("F", (i + j - 2*k) % 3)
            second[i, j] = ("F", (j - i) % 3)
    return first, second


def squared_overlap(v, w, n):
    if v[0] == w[0]:
        return int(v == w)
    standard = v if v[0] == "E" else w
    return Fraction(1, 3) if standard[1] >= n-3 else 0


def latin(q, n, overlap):
    for i in range(n):
        for family in ([q[i, j] for j in range(n)], [q[j, i] for j in range(n)]):
            assert all(overlap(v, v) == 1 for v in family)
            assert all(overlap(v, w) == 0 for v, w in combinations(family, 2))


def orthogonal(q, s, overlap):
    for i, j in combinations(q.keys(), 2):
        assert overlap(q[i], q[j]) * overlap(s[i], s[j]) == 0
    return len(q)*(len(q)-1)//2


def application(n):
    m, t = 3, 2
    q, s = printed_pair(n)
    overlap = lambda v, w: squared_overlap(v, w, n)
    for square in (q, s):
        latin(square, n, overlap)
    tests = orthogonal(q, s, overlap)
    patterns = {"hole": 0, "arms": 0, "exterior": 0}
    for (i, j) in q:
        projections = [v[0] == "F" or v[1] >= n-m for v in (q[i,j], s[i,j])]
        inside = (i >= n-m) + (j >= n-m)
        region = ("exterior", "arms", "hole")[inside]
        if inside == 2:
            assert all(projections)
        elif inside == 1:
            assert not any(projections)
        else:
            assert sum(projections) <= 1
        patterns[region] += 1
    deficit = (t+2)*m - n
    distance2 = Fraction(deficit, (t-1)*n+2*m)
    min_frame_ceiling = 1 - Fraction(deficit, t*m)
    assert m*m < n and deficit > 0
    return dict(n=n, gram_off_diagonal_pairs=tests, cell_counts=patterns,
                distance_squared_floor=str(distance2), minimum_frame_ceiling=str(min_frame_ceiling))


def all_three_by_three_blocks(arrays,n):
    m = k = 3
    bound = Fraction((n-m)*((k+1)*m-n),k)
    histogram = Counter()
    for rows in combinations(range(n),m):
        for cols in combinations(range(n),m):
            loss = 0
            for a in arrays:
                counts = Counter(a[i,j] for i,j in product(rows,cols))
                # In a computational-basis square the block eigenvalues are the counts.
                loss += 9-sum(sorted(counts.values(),reverse=True)[:3])
            assert loss>=bound
            histogram[loss] += 1
    return dict(n=n,blocks=sum(histogram.values()),lower_bound=str(bound),minimum=min(histogram))


def rank_boundary_control():
    # F_9 = F_3[a]/(a^2-2). The first two slopes lie in its prime field.
    def square(slope):
        b, c = slope
        a = {}
        for i, j in product(range(9), repeat=2):
            x0, x1 = i%3, i//3
            y0, y1 = j%3, j//3
            a[i,j] = (x0+b*y0+2*c*y1)%3 + 3*((x1+c*y0+b*y1)%3)
        return a
    q, s, g = [square(v) for v in [(1,0), (2,0), (0,1)]]
    overlap = lambda a,b: int(a==b)
    for a in (q,s,g):
        latin(a,9,overlap)
    for a,b in combinations([q,s,g],2):
        orthogonal(a,b,overlap)
    hole = list(product(range(3),repeat=2))
    assert {q[i] for i in hole} == {s[i] for i in hole} == {0,1,2}
    assert sorted(g[i] for i in hole) == list(range(9))
    block_control = all_three_by_three_blocks([q,s,g],9)
    assert block_control["minimum"]==6 and block_control["blocks"]==7056
    return dict(frame_identity="n=m^2=9, an exact third exists and both sides of (1) equal 3 I",
                leakage=block_control)


def prime_control():
    n = 11
    arrays = [{(i,j):(i+slope*j)%n for i,j in product(range(n),repeat=2)} for slope in (1,2,3)]
    overlap = lambda a,b: int(a==b)
    for q in arrays:
        latin(q,n,overlap)
    for a,b in combinations(arrays,2):
        orthogonal(a,b,overlap)
    return all_three_by_three_blocks(arrays,n)


if __name__ == "__main__":
    applications = [application(n) for n in (10,11)]
    assert [x["distance_squared_floor"] for x in applications] == ["1/8","1/17"]
    assert [x["minimum_frame_ceiling"] for x in applications] == ["2/3","5/6"]
    ten = Fraction((10-3)*(4*3-10),3)
    assert ten==Fraction(14,3) and ten/27==Fraction(14,81)
    print(json.dumps(dict(applications=applications,order_ten_universal_loss=str(ten),
                          order_ten_single_entry_loss=str(ten/27),boundary_control=rank_boundary_control(),
                          prime_order_control=prime_control()),indent=2))
