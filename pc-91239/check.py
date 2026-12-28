"""Exact small pencils in outside-in order. Only standard-library arithmetic."""
from fractions import Fraction as F
from itertools import product

def inv(A):
    n = len(A)
    B = [row[:] + [F(i == j) for j in range(n)] for i,row in enumerate(A)]
    for i in range(n):
        k = next(k for k in range(i,n) if B[k][i])
        B[i], B[k] = B[k], B[i]
        B[i] = [z / B[i][i] for z in B[i]]
        for k in range(n):
            if k != i:
                B[k] = [x-B[k][i]*y for x,y in zip(B[k],B[i])]
    return [row[n:] for row in B]

def check(d,t):
    # radii are squares so the fractional powers are exact
    N = len(d)
    I = range(N)
    rho = [sum(d[:i+1]) for i in I]
    R = [F(1)]
    for a in t:
        R.append(R[-1]*a)
    r = [x*x for x in R]
    p = [x**5 for x in R]
    E = [[min(p[i],p[j])/max(p[i],p[j]) for j in I] for i in I]
    b = [rho[i]+sum(d[j]*(r[j]/r[i])**3 for j in range(i+1,N)) for i in I]
    M = [[F(i == j)*d[i]/2 for j in I] for i in I]
    K = [[d[i]*(F(i == j)*b[i]-F(3,5)*d[j]*E[i][j]) for j in I] for i in I]
    for i in range(1,N):
        a = t[i-1]**5
        C = F(5,6)*rho[i-1]/(1-a*a)
        M[i][i] += C
        M[i-1][i-1] += C*a*a
        M[i-1][i] = M[i][i-1] = -C*a
    g = [F(2)]
    for i in range(1,N):
        a = t[i-1]**10
        g.append(g[-1]*a+F(6,5)*(1-a)/rho[i-1])
    G = [[E[i][j]*g[min(i,j)] for j in I] for i in I]
    M0 = inv(G)
    for i in range(1,N):
        M0[i][i] += d[i]/2
    assert M == M0
    e = []
    for i in I:
        assert sum(M[i][j]*p[j] for j in I)==d[i]*p[i]/2
        a = sum((K[i][j]-F(4,5)*M[i][j])*p[j] for j in I)
        rhs = F(2,5)*(rho[i]-1) + sum(d[j]*((r[j]/r[i])**3-F(3,5)*(r[j]/r[i])**5) for j in range(i+1,N))
        assert a == d[i]*p[i]*rhs and a >= 0
        e.append(a)
    U = inv(M)
    assert sum(e[i]*U[i][j]*e[j] for i in I for j in I) <= 2*sum(e[i]**2/d[i] for i in I)

count = 0
for n in range(1,5):
    for d in product([F(1,500),F(2,3),F(3)],repeat=n-1):
        for t in product([F(1,25),F(11,12),F(9999,10000)],repeat=n-1):
            check((F(1),)+d,t)
            count += 1
print("Exact finite pencils, impulse, inverse Gram and quadratic residual bound:", count)
