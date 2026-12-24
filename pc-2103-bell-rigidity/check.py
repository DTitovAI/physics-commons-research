"""Finite tests of the reductions, not a verifier of the classification."""
from itertools import combinations, permutations, product
from fractions import Fraction as Q
from math import sqrt
if not __debug__:
    raise SystemExit("Use ordinary Python without -O")

def tr(A):
    return list(map(list, zip(*A)))
def adj(A):
    return [[x.conjugate() for x in row] for row in tr(A)]
def mm(A, *rest):
    for B in rest:
        assert len(A[0]) == len(B)
        A = [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
    return A
def diag(d):
    return [[x if i==j else 0 for j in range(len(d))] for i,x in enumerate(d)]
def err(A,B):
    return max(abs(a-b) for u,v in zip(A,B) for a,b in zip(u,v))
def parity(p):
    return (-1)**sum(p[i]>p[j] for i,j in combinations(range(len(p)),2))
def det(A):
    from math import prod
    return sum(parity(p)*prod(A[i][j] for i,j in enumerate(p))
               for p in permutations(range(len(A))))
def minor(A):
    return max(abs(A[i][j]*A[k][l]-A[i][l]*A[k][j])
               for i,k in combinations(range(4),2) for j,l in combinations(range(4),2))
def product_error(A):
    return minor([[A[2*i+k][2*j+l] for k,l in product(range(2),repeat=2)]
                  for i,j in product(range(2),repeat=2)])

# Exact checks on a tangent plane and on balanced transverse planes.
H = [[5,2],[2,3]]
T = [[1,Q(-2,3)],[0,1]]
assert mm(T,H,tr(T)) == diag([Q(11,3),3])
ds = []
for k in range(100):
    r = Q(k,100)
    a,b = (1+r)/2,(1-r)/2
    d = a*b/(a*a+b*b)
    assert d == (1-r*r)/(2*(1+r*r))
    ds.append(d)
assert all(a>b for a,b in zip(ds,ds[1:]))
print("Rational shear and 100 balanced normal forms passed")

I = diag([1]*4)
ix = range(4)
edges = list(combinations(ix,2))
count = 0
for signs in product([-1,1],repeat=6):
    H = [[0]*4 for _ in ix]
    for (i,j),s in zip(edges,signs):
        H[i][j] = H[j][i] = s
    T = diag([1]+H[0][1:])
    G = mm(T,H,T)
    assert G[0][1:] == [1]*3
    equal_sums = len(set(mm(G,G)[0][1:]))==1
    common_sign = len({G[i][j] for i,j in edges if i})==1
    assert equal_sums == common_sign
    count += equal_sums
assert count == 16
odd = 0
for p in permutations(ix):
    choices = [s for s in product([-1,1],repeat=4)
               if parity(p)*s[0]*s[1]*s[2]*s[3]==1]
    assert len(choices)==8
    good = [s for s in choices if all(s[i]*s[j]==1 for i,j in edges)]
    assert len(good) == (2 if parity(p)==1 else 0)
    odd += not good
assert odd == 12
print("64 sign patterns, 16 pass the pair sums. All 12 odd permutations excluded for nonzero common off-diagonal")

# A transverse equal-entanglement example. Use orthonormal magic columns
# and multiply the uniform direction by a non-real phase.
J = [[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]]
B = [[x/sqrt(2) for x in row] for row in
     [[1,1j,0,0],[0,0,1j,1],[0,0,1j,-1],[1,-1j,0,0]]]
z = (3+4j)/5
def shift(x):
    return [[I[i][j]+(x-1)/4 for j in ix] for i in ix]
E = mm(B,shift(z))
S = mm(tr(E),J,E)
assert err(mm(adj(E),E),I)<1e-12 and err(S,shift(z*z))<1e-12
assert abs(S[0][1])>0.3 and abs(S[0][0]**2-S[0][1]**2)>0.1
p = [.94,.03,.02,.01]
assert p[0] > (1+sqrt(1-abs(S[0][0])**2))/2
Y = mm(E,diag(list(map(sqrt,p))))
Yinv = mm(diag([1/sqrt(x) for x in p]),adj(E))
rho = mm(Y,adj(Y))
K = mm(tr(Y),J,Y)
v = [[1],[0],[0],[0]]
for _ in range(100):
    u = mm(K,v)
    norm = sqrt(sum(abs(x)**2 for x, in u))
    v = [[x.conjugate()/norm] for x, in u]
vv = mm(v,adj(v))
D = [[I[i][j]-2*vv[i][j] for j in ix] for i in ix]
F = mm(Y,D,Yinv)
U = mm(E,[I[1],I[0],I[2],I[3]],adj(E))
A = mm(U,F)
assert max(abs(det(X)+1) for X in (U,F))<1e-11
assert abs(det(A)-1)<1e-11
assert max(err(mm(tr(X),J,X),J) for X in (U,F,A))<1e-11
assert err(mm(F,rho,adj(F)),rho)<1e-11
assert err(mm(A,rho,adj(A)),mm(U,rho,adj(U)))<1e-11
assert product_error(U)>0.1 and product_error(A)<1e-11
print("Floating-point transposition: product test fails before reflection, passes after. State and form residuals below 1e-11")
