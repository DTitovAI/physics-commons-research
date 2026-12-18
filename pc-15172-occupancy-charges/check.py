"""Rational box proof for the universal constant, followed by small graph audits."""
from fractions import Fraction as Q
from math import factorial as fac
from itertools import combinations


def exp_lower(z):
    # Taylor's remainder is positive after the term of degree 29.
    p = sum((-z)**i / fac(i) for i in range(30))
    return Q((10**8 * p) // 1, 10**8)


def certify():
    assert exp_lower(Q(2)) > Q(1, 8)
    assert sum(Q(5, 2)**i / fac(i) for i in range(9)) > 12
    assert Q(9, 64) + Q(1, 432) < Q(3, 20)
    assert Q(6, 5) * exp_lower(Q(2)) > Q(3, 20)
    # For D in [5/2,6] lower-bound V and W separately.
    table = []
    for j in range(105):
        d = Q(5, 2) + Q(j, 30)
        table.append((exp_lower(d + Q(1, 30)), Q(11, 12)*(1-Q(7, 2)/(1+d))))
    count = 0
    for i in range(250):
        h = 2 + Q(i, 50)
        b = 7/h - 1
        loss = sum(b**k / fac(k)*max(0, (h+Q(1, 50))/(k+1)-1)
                   for k in range(1, 6))
        u = Q(24, 5)*(h-Q(1, 2))
        low = u*exp_lower(Q(5, 2))
        assert low > loss, (h, low, loss)
        for e, w in table:
            v = u*e
            assert v + Q(12, 5)*w > loss, (h, e, w, loss)
            # (low-v) l^2 + (v-w-loss) l + w > 0 for 0 < l <= 1.
            a, c = low-v, v-w-loss
            assert a > 0 and w >= 0
            if c < 0 and -c < 2*a:
                assert 4*a*w > c*c, (i, e, a, c, w, loss)
            # Otherwise the infimum is at l=1, already checked, or l=0.
            # At l=0 with c >= 0, the strictly positive a*l*l suffices.
            count += 1
    print("Strict rational box tests:", count, "boxes,", len(table), "D intervals")


def graph(n, mask):
    vs = range(n)
    N = [set() for _ in vs]
    for i, (x,y) in enumerate(combinations(vs, 2)):
        if mask >> i & 1:
            N[x].add(y)
            N[y].add(x)
    return N


def audit(N, lam):
    V = range(len(N))
    d = list(map(len, N))
    w = [lam/(1+(i+1)*lam) for i in d]
    L = [{v for v in N[x] if w[v] > 2*w[x]} for x in V]
    Z = mass = defect = 0
    direct = [[0 for _ in V] for _ in V]
    singly = [[0 for _ in V] for _ in V]
    for mask in range(1 << len(N)):
        S = {x for x in V if mask >> x & 1}
        if any(S & N[x] for x in S):
            continue
        val = lam**len(S)
        Z += val
        mass += val*len(S)
        for v in V:
            T = S & N[v]
            if len(T) >= 2:
                defect += val*(sum(w[x] for x in T)-w[v])
                for x in T:
                    direct[x][v] += val*(w[x]-w[v]/len(T))
            elif len(T) == 1:
                singly[next(iter(T))][v] += val
    assert all(singly[x][v]==singly[v][x] for x in V for v in N[x])
    assert mass-Z*sum(w) == defect == sum(map(sum,direct))
    path = any(N[x]-N[v]-{v} for x in V for v in N[x])
    if max(d,default=0)*lam <= 6:
        assert (defect > 0) if path else (defect == 0)
        for x in V:
            if not L[x]:
                continue
            for v in L[x]:
                Y = N[x]-N[v]-{v}
                pot = 0
                for y in Y-L[x]:
                    keep = Q(1,5) if x in L[y] else 1
                    pot += keep*direct[x][y]/len(L[x])
                assert direct[x][v]+Q(4,5)*direct[v][x]+pot > 0
    return any(s<0 for row in direct for s in row)


if __name__ == "__main__":
    certify()
    cases = negative = 0
    for n in range(6):
        for mask in range(1 << (n*(n-1)//2)):
            N = graph(n, mask)
            for lam in [Q(1,3), Q(6, max(1, max(map(len,N),default=0))), Q(11)]:
                negative += audit(N, lam)
                cases += 1
    print("Graph/activity pairs through five vertices:", cases)
    N = [set() for _ in range(9)]
    for x,y in [(0,1),(0,2)] + [(z,j) for z in [1,2] for j in range(3,9)]:
        N[x].add(y)
        N[y].add(x)
    assert audit(N, Q(6,7))
    print("K(2,7) at 6/7 has a negative oriented contribution and a positive gap.")
    # x has neighbor v plus 29 centers, each with 29 leaf children.
    # v has four other neighbors forming a clique. The x-v reverse
    # orientation alone is insufficient even if credited in full.
    lam = Q(1,5)
    ratio = (1+31*lam)/(1+6*lam)
    loss = 4*lam*(ratio/2-1)
    activity = lam/(1+lam)**29
    opposite = ratio*((1+activity)**29-1)
    assert loss > Q(1,2) and opposite < Q(1,10)
    print("Double-star control: loss > 1/2 and full reverse gain < 1/10.")
    print("Checks passed.")
