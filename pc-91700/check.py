"""Finite rational checks of the proof's local algebra. No simulation."""
from fractions import Fraction as Q
from itertools import product
from random import Random
rng = Random(91700)
vals = [Q(1,5), Q(1), Q(11,2)]
curves = 0
for x,y,z,t,r in product(vals, repeat=5):
    # p=(x,y), q=(z,t). Fix the positive inverse-Gaussian sample r.
    l, m = x+z, y+t
    def response(c):
        return x*z/l + y*t/m + (x*t-y*z)**2*c*r/(l*m*(l*m*r+c*(l+m)))
    def boundary(c):
        return (c+x)*z/(c+x+z)
    for fun in (response, boundary):
        a,b,c = vals
        assert 0 <= (fun(c)-fun(b))/(c-b) <= (fun(b)-fun(a))/(b-a) <= 1
        curves += 1
print("Two-site and terminal secant checks:", curves)

def inverse(A):
    n = len(A)
    B = [list(map(Q,row))+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        assert B[j][j] > 0
        B[j] = [x/B[j][j] for x in B[j]]
        for i in range(n):
            if i != j:
                B[i] = [x-B[i][j]*y for x,y in zip(B[i],B[j])]
    return [row[n:] for row in B]

def make():
    W = [[Q(0)]*6 for _ in range(6)]
    for i,j in [(0,1),(1,2),(0,3),(2,3),(2,4),(3,5),(4,5)]:
        W[i][j] = W[j][i] = rng.choice(vals)
    H = [[-x for x in row] for row in W]
    for i in range(6):
        H[i][i] = sum(W[i])+rng.choice(vals)
    return W,H

def cut(W,H,wrong=False):
    A,S,C = range(2), range(2,4), range(4,6)
    def sub(D):
        return inverse([[H[i][j] for j in D] for i in D])
    left, right = sub(A), sub(C)
    G = inverse(H)
    middle = sub(S) if wrong else [row[2:4] for row in G[2:4]]
    value = sum(left[0][i]*W[i][v]*middle[v-2][w-2]*W[w][j]*right[j-4][1]
                for i,v,w,j in product(A,S,S,C))
    return G[0][5],value

for _ in range(70):
    W,H = make()
    a,b = cut(W,H)
    assert a == b > cut(W,H,True)[1]
    G = inverse(H)
    H[4][4] += Q(1,3)
    shifted = inverse(H)
    assert all(0 < shifted[i][j] < G[i][j] for i,j in product(range(6),repeat=2))
    H[4][4] -= Q(1,3)
    u = [row[0]/G[0][0] for row in G]
    m = [sum(w*v for w,v in zip(row,u))*u[i] for i,row in enumerate(W)]
    assert m[0] >= W[0][1]**2/H[1][1]
    for i in range(1,6):
        assert m[i] == H[i][i]*u[i]**2
print("Schur cuts, deliberate wrong middle inverse, shifts and pinned ratios: 70 each")
print("Finite identities only. The probability bounds use the analytic argument.")
