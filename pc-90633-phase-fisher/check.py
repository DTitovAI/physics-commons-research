"""Exact tests for Schur channels at gamma = 2 log(1/q). Python 3.9+."""
from fractions import Fraction as F
from itertools import product


if not __debug__:
    raise RuntimeError("Use normal assertions")


def mat(n, f):
    return [[F(f(i, j)) for j in range(n)] for i in range(n)]


def diag(v):
    return mat(len(v), lambda i, j: v[i] if i == j else 0)


def tr(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    return [[sum(u*v for u, v in zip(row, col)) for col in tr(b)] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def add(a, b):
    return mat(len(a), lambda i, j: a[i][j]+b[i][j])


def had(a, b):
    return mat(len(a), lambda i, j: a[i][j]*b[i][j])


def solve(a, b):
    n = len(a)
    rows = [x+y for x, y in zip(a, b)]
    for i in range(n):
        k = next(k for k in range(i, n) if rows[k][i])
        rows[i], rows[k] = rows[k], rows[i]
        r = rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(n):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], r)]
    return [r[n:] for r in rows]


def inverse(a):
    return solve(a, diag([1]*len(a)))


def sld(r, d):
    n = len(r)
    z = list(product(range(n), repeat=2))

    def entry(u, v):
        i,j = z[u]
        k,l = z[v]
        return r[i][k]*(j == l) + (i == k)*r[l][j]
    x = solve(mat(n*n, entry), [[2*d[i][j]] for i,j in z])
    L = mat(n, lambda i,j: x[i*n+j][0])
    assert L == tr(L)
    assert add(mul(L,r), mul(r,L)) == add(d,d)
    value = trace(mul(L,d))
    assert value == trace(mul(r,mul(L,L)))
    return L,value


def kernel(levels, q):
    n = len(levels)
    g = mat(n, lambda i,j: q**((levels[i]-levels[j])**2))
    dot = mat(n, lambda i,j: -F((levels[i]-levels[j])**2,2)*g[i][j])
    return g,dot


def single(q, amplitudes, levels):
    # All normalizations enter through outer products.
    g,dot = kernel(levels,q)
    x = list(map(F,amplitudes))
    n = len(x)
    w = sum(i*i for i in x)
    p = [i*i/w for i in x]
    inp = mat(n,lambda i,j: x[i]*x[j]/w)
    r,d = had(inp,g),had(inp,dot)
    L,j = sld(r,d)
    Y = had(inp,L)
    Z = mul(Y,mul(diag([1/t for t in p]),Y))
    assert 2*trace(mul(dot,Y))-trace(mul(g,Z)) == j
    H = mul(diag([1/a for a in x]),mul(L,mul(diag(x),g)))
    assert add(H,tr(H)) == add(dot,dot)
    assert all(H[i][i] == 0 for i in range(n))
    K = mul(mul(H,inverse(g)),tr(H))
    assert sum(p[i]*K[i][i] for i in range(n)) == j
    if levels == [0,1]:
        assert j == q*q*p[0]*p[1]/(1-q*q)
    return r,d,j


def binary(q, E, n):
    # Check the full Gram matrix, without treating the tail as orthogonal.
    g,dot = kernel(list(range(n)),q)
    H = mat(n,lambda i,j: 2*dot[i][j] if i>j else 0)
    H[0][1],H[1][0] = -q*E,-q*(1-E)
    coef = mul([r[:2] for r in H[:2]],inverse([r[:2] for r in g[:2]]))
    H[:2] = mul(coef,g[:2])
    for i in range(2,n):
        for j in range(2):
            H[i][j] = 2*dot[i][j]-H[j][i]
    assert add(H,tr(H)) == add(dot,dot)
    K = mul(mul(H,inverse(g)),tr(H))
    for i in range(n):
        upper = q*q*(E*E+(1-2*E)*i)/(1-q*q)
        assert K[i][i] == upper if i<2 else K[i][i] < upper
    return (1-E)*K[0][0]+E*K[1][1]


count=0
for q in [F(1,2),F(1,5),F(1,32)]:
    for indices in [[0,1],[0,2],[0,1,2],[0,2,4],[1,3,4,5]]:
        for x in [[1]*len(indices),[10000]+[1]*(len(indices)-1),
                  list(range(1,len(indices)+1))]:
            single(q,x,indices)
            count+=1
print("SLD, primal and lifted derivative costs agree:",count)
# A coherent sequential control. The second input has a parameter derivative.
count=0
for q in [F(1,2),F(1,5),F(1,32)]:
    g,dot = kernel([0,1],q)
    for x in [[3,1],[1,1],[1,7]]:
        r,d,j = single(q,x,[0,1])
        for u,v in [(3,4),(5,12),(8,15)]:
            norm = u*u+v*v
            rot = [[F(u),F(v)],[-F(v),F(u)]]
            change = lambda a: [[z/norm for z in row] for row in mul(mul(rot,a),tr(rot))]
            t,td = change(r),change(d)
            _,value = sld(had(g,t),add(had(g,td),had(dot,t)))
            cost2 = q*q*t[0][0]*t[1][1]/(1-q*q)
            mean = (r[1][1]+t[1][1])/2
            assert value <= j+cost2 <= 2*q*q*mean*(1-mean)/(1-q*q)
            count+=1
print("sequential controls with both derivative terms:",count)
ratio = lambda q: ((1+q)/(1-q)**3+(q+q**4)/(1-q))**2/(1-2*q/(1-q))
q = F(1,32)
assert ratio(q) == F(1296836434926180225,891469187615031296) < F(3,2)
assert ratio(F(1,16))>F(3,2)
print("tail majorant at q=1/32:",ratio(q))
for z,e,n in product([q,F(1,50)],[F(1,8),F(1,10000)],[2,3,6,9]):
    assert binary(z,e,n) == z*z*e*(1-e)/(1-z*z)
print("full Gram head certificates:",16)
print("q=1/32, E=1/8, QFI:",binary(q,F(1,8),7))
# A wrong extension ignoring head-tail overlaps need not work.
g,dot = kernel([0,1,2],F(1,2))
H = [[F(0),-F(1,4),F(0)],[-F(1,4),F(0),F(0)],[2*dot[2][0],2*dot[2][1],F(0)]]
assert add(H,tr(H)) == add(dot,dot)
bad = mul(mul(H,inverse(g)),tr(H))
assert bad[0][0] > F(1,12)
print("wrong zero cross block: cost above intended 1/12:",bad[0][0])
print("finite checks passed")
