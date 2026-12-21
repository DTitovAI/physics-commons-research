"""Finite, massive, three-dimensional checks. No extrapolation to a singular mode."""
from math import log, sqrt, tanh
from itertools import product

def dagger(A):
    return [[a.conjugate() for a in row] for row in zip(*A)]
def mul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]
def trace(A):
    return sum(row[i] for i, row in enumerate(A)).real
def sub(A, ix):
    return [[A[i][j] for j in ix] for i in ix]
def chol(A):
    n = len(A)
    L = [[0.0]*n for _ in A]
    for i in range(n):
        for j in range(i+1):
            z = A[i][j] - sum(L[i][k]*L[j][k].conjugate() for k in range(j))
            if i == j:
                assert z.real > 0 and abs(z.imag) < 1e-7
                L[i][i] = sqrt(z.real)
            else:
                L[i][j] = z/L[j][j]
    return L
def logdet(A):
    return 2*sum(log(row[i]) for i,row in enumerate(chol(A)))
def eig(A):
    A = [[x.real for x in row] for row in A]
    n = len(A)
    for _ in range(100*n*n):
        a, i, j = max((abs(A[i][j]),i,j) for i in range(n) for j in range(i))
        if a < 1e-12:
            return [A[i][i] for i in range(n)]
        z = (A[j][j]-A[i][i])/(2*A[i][j])
        t = (1 if z >= 0 else -1)/(abs(z)+sqrt(1+z*z))
        c = 1/sqrt(1+t*t)
        s = c*t
        A[i][i] -= t*A[i][j]
        A[j][j] += t*A[i][j]
        A[i][j] = A[j][i] = 0.0
        for k in range(n):
            if k in (i,j):
                continue
            x,y = A[k][i], A[k][j]
            A[i][k] = A[k][i] = c*x-s*y
            A[j][k] = A[k][j] = s*x+c*y
    raise ArithmeticError
def entropy(X, P, ix):
    L = chol(sub(X, ix))
    ev = eig(mul(dagger(L), mul(sub(P,ix), L)))
    def h(x):
        assert x >= -2e-11
        return x*log(x) if x > 1e-14 else 0.
    return sum(h((sqrt(y)+1)/2)-h((sqrt(y)-1)/2) for y in ev)

pts = list(product((0,1), repeat=3))
A = [0,1,2]
B = [i for i in range(8) if i not in A]
ai,bi = A+[x+8 for x in A], B+[x+8 for x in B]
def ft(f):
    values = [sum(f[p]*(-1)**(bin(p & x).count("1")) for p in range(8))/8 for x in range(8)]
    return [[values[i ^ j] for j in range(8)] for i in range(8)]
def build(a,b,z):
    X,P,Z = ft(a),ft(b),ft(z)
    return [x+y for x,y in zip(X,Z)]+[x+y for x,y in zip(dagger(Z),P)]
def symbols(t,u):
    N,Q = [],[]
    for x,p in zip(xs,ps):
        a,b = x+u,p+u
        h = a*b-t*t
        g = 1+u*(a+b)+u*u*h
        N.append(((a+u*h)/g,(b+u*h)/g,1j*t/g))
        Q.append((b/h+u,a/h+u,-1j*t/h))
    return build(*zip(*N)),build(*zip(*Q))
def pair(M,Q):
    return logdet(sub(M,ai))+logdet(sub(Q,ai)),trace(mul(sub(M,ai),sub(Q,ai)))-len(ai)
def powers(R):
    X = R
    y = []
    for j in range(1,121):
        y.append(trace(X)/j)
        X = mul(X,R)
    return sum(y)

for beta in (.8, 4., float('inf')):
    w = [sqrt(.07 + 4*sum(a*p for a,p in zip((.45,1.,1.4),v))) for v in pts]
    xs = [1/(x*tanh(beta*x/2)) for x in w]
    ps = [x/tanh(beta*x/2) for x in w]
    X,P = ft(xs),ft(ps)
    mi = entropy(X,P,A)+entropy(X,P,B)-entropy(X,P,list(range(8)))
    for t in (0,.4,.89,.9999):
        M,Q = symbols(t,0)
        J,E = pair(M,Q)
        assert abs(J-logdet(sub(M,ai))-logdet(sub(M,bi))+logdet(M)) < 5e-9
        assert abs(E+sum(M[i][j]*Q[j][i] for i in ai for j in bi)) < 1e-8
        for u in (.015,.2,.8):
            N,U = symbols(t,u)
            j,e = pair(N,U)
            assert -1e-9 <= J-j <= E-e+1e-8
            if u == .8:
                R = [[(i==k)-u*z for k,z in enumerate(row)] for i,row in enumerate(N)]
                assert abs(powers(R)-powers(sub(R,ai))-powers(sub(R,bi))-j) < 2e-11
    # Half the integral of J, t = 1 - s^4.
    steps = 160
    q = 0.
    for i in range(1,steps+1):
        s = i/steps
        weight = 1 if i==steps else (4 if i%2 else 2)
        q += weight*2*s**3*pair(*symbols(1-s**4,0))[0]/(3*steps)
    assert abs(q-mi)<1e-6
    print('beta',beta,'entropy MI %.6f'%mi,'determinant MI %.6f'%q)
print('PASS: 36 clipping inequalities, 12 crossing and Schur tests, 12 power sums, 3 entropy integrals')

# Stress mixed soft orders and the dyadic summability margins.
tested = 0
for d in range(3,38):
    for Z in range(1,(d-1)//2+1):
        for zmin in range(1,Z+1):
            assert min(2*d-2*Z+zmin,2*d-Z,2*d)>d+1
            assert 1+2*Z-(4*Z+8)//2 == -3
            tested += 1
assert 2*2-2+1 == 2+1  # marginal exponent, outside theorem
print('admissible dimension and order triples:',tested)
