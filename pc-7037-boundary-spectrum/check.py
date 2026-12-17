"""Exact finite checks of the cyclic word weights. Only the standard library."""
from fractions import Fraction as F
from itertools import product

S = range(4)
I = [[int(i == j) for j in S] for i in S]
w = (2, 1, 1, 1)
# 64 times the stochastic matrices
B = [[[8]*4 for _ in S],
     [[0,32,0,0],[32,0,0,0],[0,0,1,0],[0,0,0,1]],
     [[4*w[i]*w[j] for j in S] for i in S]]
B += [[[64-sum(A[i][j] for A in B) for j in S] for i in S]]
assert min(x for t in (0,2,3) for row in B[t] for x in row) >= 4
assert all(sum(A[i][j] for A in B) == 64 for i in S for j in S)

def weight(word):
    P = I
    for b in word:
        A = B[b]
        P = [[sum(row[k]*A[k][j] for k in S) for j in S] for row in P]
    return sum(P[i][i] for i in S)

def direct(word):
    return sum(prodpath(word,h) for h in product(S,repeat=len(word)))

def prodpath(word,h):
    y = 1
    for i,b in enumerate(word):
        y *= B[b][h[i-1]][h[i]]
    return y

for L in range(3,8):
    vals = []
    for word in product(S,repeat=L):
        z = weight(word)
        if L <= 4:
            assert direct(word) == z
        if word == (1,)*L:
            assert z == 2 + (0 if L%2 else 2*32**L)
        else:
            assert z >= 4**L
        vals.append(z)
    vals.sort()
    assert vals[0] > 0 and sum(vals) == 256**L
    if L%2:
        assert vals[0] == 2 and vals[1] >= 4**L
    print("L",L,"words",len(vals),"two smallest numerators",*vals[:2])

for n in range(1,49):
    for m in (n,n+1):
        def f(a,b):
            return weight((a,)+(1,)*n+(b,)+(0,)*m)
        t = F(1,32**n)
        a = 4 if n%2 else 5
        R = F(f(2,2)*f(0,0),f(0,2)*f(2,0))
        assert R == (a+2*t)*(2+2*t)/(3+2*t)**2
        assert (R < 1 if n%2 else R > 1)
print("Exact mixed ratio: 96 tests passed, both parities of L and of the run")
