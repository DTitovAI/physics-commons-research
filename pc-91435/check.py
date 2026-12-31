"""Independent checks of the fast map, the three-wall calculation and the physical example."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from math import gcd, lcm, pi
from itertools import combinations, permutations


def period(a, repetitions=1):
    """Integer position units 1/M in the fast impulse system. No tie breaking."""
    M = lcm(*a)
    times = sorted({h*M//x for x in a for h in range(1, 2*x, 2)})
    X, V, history = [0]*3, [0]*3, []
    for _ in range(repetitions):
        last = 0
        for t in times:
            X = [x+(t-last)*v for x, v in zip(X, V)]
            hits = [s for s, b in enumerate(a) if t*b % (2*M) == M]
            for i in hits:
                for y in set(range(3))-set(hits):
                    z = ((t*a[y]+M) % (2*M))-M
                    assert (a[i]*z) % M == 0
                    V[y] -= a[i]*z//M
            order = sorted(hits, key=lambda s: -F(X[s], a[s]))
            for i, j in combinations(order, 2):
                assert X[i]*a[j] > X[j]*a[i]
                V[i] += a[j]
                V[j] -= a[i]
            if len(order) > 1:
                history.append(tuple(a[i] for i in order))
            last = t
        X = [x+(2*M-last)*v for x, v in zip(X, V)]
    return history, X, V, M


def saw_sum(x, y):
    return sum((y-h)*F((x*h+y) % (2*y)-y, y) for h in range(1, y, 2))


def resolved():
    # Affine offsets and slopes as polynomials modulo tau^3.
    def vec(a):
        return [F(a), F(0), F(0)]
    def add(x, y, c=1):
        return [u+c*v for u, v in zip(x, y)]
    def mul(x, y):
        return [sum(x[k]*y[i-k] for k in range(i+1)) for i in range(3)]
    def div(x, y):
        h = vec(0)
        for i in range(3):
            h[i] = (x[i]-mul(h, y)[i])/y[0]
        return h
    a = (3, 5, 19)
    L = list(map(vec, a))
    offset = [vec(0) for _ in a]
    hits = [1, 1, 1]
    central = []
    for _ in range(sum((b+1)//2 for b in a)):
        choices = [div(add(vec(level), c, -1), v) for level, c, v in zip(hits, offset, L)]
        t, i = min((t, i) for i, t in enumerate(choices))
        assert choices.count(t) == 1
        if t[0] == 1:
            central.append((a[i], t[1], t[2]))
        for j in range(3):
            if i != j:
                diff = add(add(mul(L[j], t), offset[j]), vec(hits[j]-1), -1)
                kick = mul(L[i], diff)
                lost = [F(0), kick[0], kick[1]]
                L[j] = add(L[j], lost, -1)
                offset[j] = add(offset[j], mul(t, lost))
        hits[i] += 2
    print("First group for (3,5,19), position and coefficients of tau and tau^2:")
    for record in central:
        print(*record)
    assert central[1][1] == central[2][1] and central[1][2] < central[2][2]


def corner_cases():
    resolved()
    for m in range(2, 72, 2):
        i, j, k = m+1, m-1, m*m+1
        assert saw_sum(i, k) == saw_sum(j, k) == F(m*(m*m+2), 6)
        for b in i, j:
            assert saw_sum(k, b) == -F(b*b-1, 12)
    for reps in (1, 2, 5):
        o, x, v, M = period((12, 20, 49), reps)
        assert o == ([(20, 12)]*2+[(12, 20)]*2)*reps
        assert M == 2940 and v == [0]*3
        assert x == [reps*b for b in (23520, 39200, -80360)]
        assert 20*x[0] == 12*x[1]
    assert period((3, 9, 2), 4)[0] == [(9, 3)]*12
    assert period((5, 13, 43), 3)[0] == [(43, 5, 13), (43, 13, 5), (43, 13, 5)]
    print("35 zero-projection families, a bounded projection and a switch checked")


def chamber_tests():
    count = 0
    for i, j, k in permutations(range(1, 38, 2), 3):
        if k < i or any(gcd(x, y) > 1 for x, y in combinations([i, j, k], 2)):
            continue
        A = i*i+j*j+k*k
        n = [(j, -i, 0), (0, k, -j), (k, 0, -i)]
        dot = lambda a, b: sum(x*y for x, y in zip(a, b))
        B = tuple(map(sum, zip(*n)))
        u = [F(dot(t, B), A) for t in n]
        assert u == [1+F(w*(j-i-k), A) for w in (k, i, -j)]
        if min(u) <= 0:
            continue
        C = [[F(dot(a, b), A) for b in n] for a in n]
        U = max(u)
        assert 1 < U < F(3, 2)
        if j < i+k and 2*j*j <= i*i+k*k+j*(i+k):
            assert U+2*(U-1)/U < 2
            assert all(u[z]+2*C[z][2]*(U-1)/U <= 1 for z in (0, 1))
        else:
            assert j > max(i, k)
            assert C[0][0] > -C[0][1]
            assert max(sum(max(0, b) for b in row) for row in C) <= F(3, 2)
            assert U+3*(U-1)/U < 2
        count += 1
    print("Exact chamber tests:", count)


def mechanical(m, prec):
    """Actual free flights and two-body collisions, epsilon=1/m."""
    with localcontext() as c:
        c.prec = prec
        a = [1, 3, 5]
        y = list(map(D, a))
        v = [D(0)]*3
        z, V = D(6), D(-1)
        M = D(m*m)
        N = [0]*3
        while True:
            events = []
            for i in range(3):
                if v[i] < 0:
                    events.append((-y[i]/v[i], i, 0))
                if v[i] > V:
                    events.append(((z-y[i])/(v[i]-V), i, 1))
            if not events:
                break
            dt, i, piston = min(events)
            assert dt >= 0
            z += V*dt
            y = [x+w*dt for x, w in zip(y, v)]
            if piston:
                y[i] = z
                d = 2*(v[i]-V)/(1+M)
                v[i], V = v[i]-M*d, V+d
            else:
                y[i], v[i] = D(0), -v[i]
            N[i] += 1
        assert V > 0 and all(0 <= x <= V for x in v)
        assert abs(V*V+sum(w*w for w in v)/M-1) < D(10)**(10-prec)
        return [N[i]+float(v[i]/V if N[i] % 2 == 0 else 1-v[i]/V)
                -pi*a[i]*m/35**0.5 for i in range(3)]


if __name__ == "__main__":
    corner_cases()
    chamber_tests()
    assert period((1, 3, 5), 3)[0] == [(5, 3, 1)]*3
    target = [F(2*b, 35)+F(2*9*z, 22*35)
              for b, z in zip((-8, -4, 4), (-5, 0, 1))]
    assert target == [F(n, 385) for n in (-221, -88, 97)]
    assert sum(x*y for x, y in zip((1, 3, 5), target)) == 0
    print("Target:", *(str(x) for x in target))
    for m in (50, 200, 800, 3200):
        values = mechanical(m, 55)
        assert values == mechanical(m, 85)
        error = max(abs(x-float(y)) for x, y in zip(values, target))
        print("m =", m, "errors in max norm %.8g" % error)
    print("Finite tests only. The proof of convergence is analytic.")
