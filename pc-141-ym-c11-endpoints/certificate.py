"""YM-C11 certificate for the SU(3) plaquette lower bound. Exact rational checks, no network or data files."""
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod
from collections import defaultdict, Counter


def check(ok, context):
    if not ok:
        raise ArithmeticError(context)


a, t, r, w, c, b = map(F, ('.343', '.1784', '.5222', '.08336', '.915', '.046'))
alpha, total = 4*t + 8*w + 2*b, 4*(t+r)
check((alpha, total) == (F('1.47248'), F('2.8024')), 'weights')
dim = (1, 3, 3, 6, 6, 8)
lam = tuple(map(F, ('1', '.42253', '.42253', '.1359', '.1359', '.1622')))
up = F('.42254')
# Edge labels in order 1,3,bar3,6,bar6,8. Signed corner labels denote duals.
def corners(i, j):
    if i == j:
        return (1, 8) if i else (1,)
    if not i:
        return (3,) if j == 1 else (-3,)
    if not j:
        return (-3,) if i == 1 else (3,)
    return (-6, 3) if i == 1 else (6, -3)


def targets(i, sign):
    if i == 0:
        return (sign,)
    if i == sign:
        return (sign+2, 3-sign)
    return (0, 5)


def corner(i, j, x, y, k):
    # Squared norm before link dimension ratios, for Frobenius unit input.
    u, v = dim[x], dim[y]
    if i == j == 0:
        return F(3)
    if i == 0 or j == 0:
        return F(u if i else v, 3)
    if i == j:
        if k == 1:
            return F(u if x == y else 0, 3)
        return F(u*v - (u if x == y else 0), 24)
    if u in (1, 8):
        u, v = v, u
    check(u in (3, 6) and v in (1, 8), 'opposite arrows')
    j0 = int(u == abs(k))
    return F(j0 if v == 1 else u-j0, 3)


def cost(z, tau):
    n = sum(i != 0 for i in z)
    h = sum(i > 2 for i in z)
    pair = [z[i-1] == z[i] and z[i] in (1, 2) for i in range(4)]
    corner1 = [pair[i] and tau[i] == 1 for i in range(4)]
    j = sum(pair[i-1] and pair[i] for i in range(4))
    q = sum(corner1[i-1] and corner1[i] for i in range(4))
    return a + t*n + r*h + w*(9*q-j) + b*(3*sum(corner1)-sum(pair))


def sqrt_up(x, scale=10**8):
    m = isqrt(x.numerator*scale**2 // x.denominator)
    if F(m*m, scale**2) < x:
        m += 1
    v = F(m, scale)
    check(v*v >= x and (m == 0 or F((m-1)**2, scale**2) < x), 'sqrt')
    return v


def routes(z, tau):
    out = {}
    for s in (1, 2):
        total_norm = 0
        for y in product(*(targets(j, s) for j in z)):
            R = prod(corner(z[i-1], z[i], y[i-1], y[i], tau[i])
                     * dim[z[i]] / dim[y[i]] for i in range(4))
            total_norm += R
            if not R:
                continue
            check(y not in out, 'two signs collide')
            l = prod((up if i else 1)/lam[j] for i, j in zip(z, y))
            out[y] = sqrt_up(l*R/36)
        if 0 in z:
            check(total_norm == 1, (z, tau, s, total_norm))
    return out


def positive(M):
    # Exact symmetric elimination, returning the smallest pivot.
    check(M == list(map(list, zip(*M))), 'asymmetry')
    result = []
    while M:
        d = M[0][0]
        check(d > 0, ('nonpositive pivot', d))
        result.append(d)
        M = [[M[i][j]-M[i][0]*M[0][j]/d for j in range(1, len(M))]
             for i in range(1, len(M))]
    return min(result)


def blocks(budget=cost):
    # Code 3 is also a wildcard here for every higher representation.
    high_floor = min(budget(z, (8,)*4) for z in product(range(4), repeat=4) if 3 in z)
    check(high_floor == F('1.0436') and high_floor > c, 'unrepresented higher labels')
    boxes = defaultdict(dict)
    for z in product(range(3), repeat=4):
        for tau in product(*(corners(z[i-1], z[i]) for i in range(4))):
            if budget(z, tau) < c:
                boxes[tau][z] = routes(z, tau)
    counts, smallest, row = Counter(), F(10), c
    for tau, rows in boxes.items():
        active = sorted(rows)
        outside = sorted(set().union(*rows.values()).difference(active))
        n = len(active)
        counts[n] += 1
        check(n <= 3 and all(budget(y, tau) > c for y in outside), ('gap', tau))
        D = {y: budget(y, tau) for y in active + outside}
        B = [[c*(i == j)-rows[i].get(j, 0) for j in active] for i in active]
        row = min(row, min(map(sum, B)))
        check(row > 0, 'nonpositive diagonal surplus')
        Q = [[sum(B[i][k]*B[j][k]/(c-D[v]) for k, v in enumerate(active))
              - c*(i == j) - sum(rows[u].get(v, 0)*rows[z].get(v, 0)/(D[v]-c)
                                 for v in outside)
              for j, z in enumerate(active)] for i, u in enumerate(active)]
        smallest = min(smallest, positive(Q))
    check(counts == {1:113, 2:29, 3:4}, counts)
    check(smallest > F('.00007') and row > F('.816'), 'matrix margins')
    print('active matrices', dict(sorted(counts.items())), 'smallest pivot > 7/100000')
    return high_floor, row, smallest

# Bivariate polynomial arithmetic in x,y.
def one(i, j):
    return {(i, j): F(1)}


unit, X, Y = one(0, 0), one(1, 0), one(0, 1)
X2, Y2, XY = one(2, 0), one(0, 2), one(1, 1)


def lin(*terms):
    out = defaultdict(F)
    for k, P in terms:
        for e, v in P.items():
            out[e] += F(k)*v
    return {e: v for e, v in out.items() if v}


def mult(P, *args):
    for Q in args:
        R = defaultdict(F)
        for (i, j), v in P.items():
            for (l, m), h in Q.items():
                R[i+l, j+m] += v*h
        P = R
    return P


def dx(P):
    return {(i-1, j): v*i for (i, j), v in P.items() if i}


def dy(P):
    return {(i, j-1): v*j for (i, j), v in P.items() if j}


G = lin((F(1,6), unit), (F(1,3), X), (F(-1,2), X2), (F(1,6), Y2))
U = lin((F(1,6), unit), (F(-1,3), X), (F(1,6), X2), (F(-1,2), Y2))
V = lin((F(-1,3), Y), (F(-2,3), XY))


def gamma(P, Q):
    return lin((1, mult(G, dx(P), dx(Q))), (1, mult(U, dy(P), dy(Q))),
               (1, mult(V, dx(P), dy(Q))), (1, mult(V, dy(P), dx(Q))))


def lap(P):
    return lin((1, mult(G, dx(dx(P)))), (1, mult(U, dy(dy(P)))),
               (2, mult(V, dx(dy(P)))), (F(-8,3), mult(X, dx(P))),
               (F(-8,3), mult(Y, dy(P))))


def polynomial(g):
    for free, v in ((3, F('.81')), (1, F('.91'))):
        # m^2/(1-m^2) * 8/3 - 2(m+5/free), strictly increasing from v to 1
        check(F(8,3)*v*v > 2*(1-v*v)*(v+F(5,free)) and F(16,3)*v>2, 'score')
    h, l = gamma(g,g), gamma(g,X)
    return lin((1, X2), (-2, l), (-1, gamma(g,lap(g))), (F(1,2), lap(h)),
               (-6, gamma(g,l)), (3, gamma(X,h)), (F('2.48'), h))


def shift(D, signs):
    out = defaultdict(int)
    for (i, j), v in D.items():
        for s, weight in enumerate(signs):
            if not weight:
                continue
            for u, v1 in ((1,0), (-1,1), (0,-1)):
                x, y = i+(1-2*s)*u, j+(1-2*s)*v1
                if min(x,y) >= 0:
                    out[x,y] += weight*v
    return out


def dimension(p, q):
    return (p+1)*(q+1)*(p+q+2)//2


def kernel(N):
    from math import factorial
    scale = factorial(N)
    D = {(0,0):1}
    K = defaultdict(int)
    for j in range(N+1):
        check(sum(dimension(*z)*v for z,v in D.items()) == 6**j, 'tensor dimension')
        for z,v in D.items():
            K[z] += v*(scale//factorial(j))
        D = shift(D, (1,1))
    tail = F(6**(N+1), factorial(N+1))*F(N+2, N-4)
    for z, i in (((1,0),1), ((2,0),3), ((1,1),5)):
        check(K[z] >= (K[0,0]+scale*tail)*dimension(*z)*lam[i], 'eigenvalue floor')
    check(K[1,0] + scale*tail <= 3*K[0,0]*up, 'fundamental ceiling')
    return scale, K, tail


def signed_product(K, P):
    out = defaultdict(F)
    for (i,j), v in P.items():
        check(j%2 == 0, 'even y')
        H = K
        for _ in range(i):
            H = shift(H, (1,1))
        for _ in range(j):
            H = shift(H, (1,-1))
        scale = (-1)**(j//2)*v/6**(i+j)
        for z, h in H.items():
            out[z] += scale*h
    return out


g = lin(('.236', X), ('-.061', X2), ('.0117', Y2))


def charge(target, test=g, N=32, slope=F('8.422'), verbose=True):
    scale, K, tail = kernel(N)
    eps = F('.00002')
    P = lin((1, polynomial(test)), (-c*(2+slope), X))
    constants = [c*(a+slope*target+z)+eps for z in (0, alpha, total)]
    D = signed_product(K, P)
    for z,v in K.items():
        D[z] += constants[min(sum(z),2)]*v
    positive_mass = sum((v*dimension(*z) for z,v in D.items() if v>0), F(0))/scale
    remainder = tail*(sum(map(abs,P.values()))+max(map(abs,constants)))
    check(isinstance(positive_mass + remainder, F), 'exact arithmetic')
    if (target, N, test, slope) == (F('.455'), 32, g, F('8.422')):
        check(positive_mass == 0 and remainder < F('1.21e-10'), 'mass and tail')
    if verbose:
        print('target',target,'positive mass, tail (display only)',
              float(positive_mass), float(remainder))
    return positive_mass + remainder < eps


if __name__ == '__main__':
    blocks()
    check(charge(F('.455')), 'character inequality')
    check(not charge(F('.4551')), 'fixed parameters control')
    check(not charge(F('.455'), lin(('.17434', X))), 'linear test control')
    print('PASS')
