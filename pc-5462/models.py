"""Exact Laurent checks of the two finite models. Python >= 3.9, standard library.
Variables X=e^(ix), Y=e^(iy), D=e^(-iz/2), W=e^(it), J=i. Only J^2=-1 is reduced.
"""
from itertools import product

if not __debug__:
    raise RuntimeError("Please enable assertions")


class P(dict):
    def __add__(self, b):
        a = P(self)
        for k, v in poly(b).items():
            a[k] = a.get(k, 0) + v
            if not a[k]:
                del a[k]
        return a

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        out = P()
        for u, v in self.items():
            for w, z in poly(b).items():
                e = tuple(x + y for x, y in zip(u, w))
                out += mon(e, v*z)
        return out

    __rmul__ = __mul__

    def star(self):
        return sum((mon(tuple(-i for i in e), v) for e, v in self.items()), P())


def mon(e, v=1):
    q, r = divmod(e[4], 2)
    return P({e[:4]+(r,): (-v if q % 2 else v)}) if v else P()


def poly(v):
    return v if isinstance(v, P) else mon((0,)*5, v)


X, Y, D, W, J = (mon(tuple(int(i == j) for j in range(5))) for i in range(5))


def sub(p, *, flip=False, w=None, x=None):
    total = P()
    for (a, b, d, t, j), v in poly(p).items():
        if flip:
            a = -a
        if w is not None:
            j += w*t  # W=J^w
            t = 0
        if x is not None:
            j += x*a  # X=J^x
            a = 0
        total += mon((a, b, d, t, j), v)
    return total


def mat(*rows):
    return [[poly(x) for x in row] for row in rows]


def change(a, **kw):
    return [[sub(x, **kw) for x in row] for row in a]


def dag(a):
    return [[v.star() for v in col] for col in zip(*a)]


def mul(*args):
    a = args[0]
    for b in args[1:]:
        assert len(a[0]) == len(b)
        a = [[sum((x*y for x, y in zip(row, col)), P())
              for col in zip(*b)] for row in a]
    return a


def scale(c, a):
    return [[c*v for v in row] for row in a]


def block(a, b, c, d):
    return [x+y for x,y in zip(a,b)] + [x+y for x,y in zip(c,d)]


def diag(a, b):
    return block(a, O, O, b)


def twist(a, k):
    return dag(a) if k == -1 else a


def A(x):
    return mat([x, 0], [0, x.star()])


I = A(poly(1))
O = scale(0, I)
Z = mat([1, 0], [0, -1])
V = mat([0, D*D], [1, 0])
U = A(X)
assert mul(V,V) == scale(D*D,I)
assert mul(V,dag(V)) == I
assert mul(V,U,dag(V)) == dag(U)
assert change(U,x=0) == I and change(U,x=2) == scale(-1,I)
print("Glide root exchange, covariance and boundary values +I,-I: OK")

# Four times the Hermitian parent. No division in the coefficient ring.
w = 2*(1-D*D) - J*(1+D*D)*(X-X.star())
d = 2*(X+X.star())
H = mat([d,w],[w.star(),-d])
gap = 16-(D-D.star())*(D-D.star())*(X+X.star())*(X+X.star())
assert dag(H) == H
assert mul(H,H) == scale(gap,I)
assert mul(V,H,dag(V)) == scale(-1,change(H,flip=True))
assert mul(V,Z,dag(V)) == scale(-1,Z)
col = mat([D],[1])
assert mul(V,col) == scale(D,col)
for phase, sign in [(0,1),(2,-1)]:
    lam = 4*sign - 2*(D.star()-D)
    assert mul(change(H,x=phase),Z,col) == scale(lam,col)
    assert lam*lam.star() == sub(gap, x=phase)
print("Glide parent Hermiticity, antisymmetry, gap polynomial and sector phases: OK")

S = block(O,V,I,O)
I4 = diag(I,I)
assert mul(S,dag(S)) == I4
assert mul(S,S) == diag(V,V)
assert mul(S,S,S,S) == scale(D*D,I4)
for c, k in product([1,-1], repeat=2):
    def B(x,y):
        return diag(A(x), scale(c,twist(A(y),k)))

    T = B(X,Y)
    T0 = B(poly(1),poly(1))
    assert mul(T,dag(T)) == I4
    assert mul(S,twist(T,k),dag(S)) == scale(c,B(Y.star(),X))
    assert mul(S,twist(T0,k),dag(S)) == scale(c,T0)
    assert mul(B(X,poly(1)),dag(T0)) == diag(U,I)
    print(f"Screw c={c:+} kappa={k:+}: fourth power, gap, symmetry, restriction OK")

# R2 = 2 R(t). The displayed F4 equals four times the whole two-copy path.
a, b = W+W.star(), -J*(W-W.star())
R2 = block(scale(a,I),scale(-b,I),scale(b,I),scale(a,I))
C = diag(I,V)
F4 = mul(dag(C),diag(U,I),R2,diag(I,dag(U)),dag(R2),C)
assert change(F4,w=0) == scale(4,diag(U,U))
assert change(F4,w=1) == scale(4,I4)
assert mul(F4,dag(F4)) == scale(16,I4)
VV = diag(V,V)
assert mul(VV,F4,dag(VV)) == change(F4,flip=True)
print("Two-copy contraction for all parameters: both endpoints, unitarity, covariance OK")
