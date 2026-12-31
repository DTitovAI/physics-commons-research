"""PC-91663. Exact arithmetic for the resource and separation certificate."""
from fractions import Fraction as F
from itertools import product


def psd_rank(mat):
    a = [r[:] for r in mat]
    assert list(zip(*a)) == list(map(tuple, a))
    rank = 0
    for j in range(len(a)):
        p = a[j][j]
        assert p >= 0
        if not p:
            assert not any(a[j][j:])
            continue
        rank += 1
        for k in range(j+1, len(a)):
            for l in range(j+1, len(a)):
                a[k][l] -= a[k][j]*a[j][l]/p
    return rank


def zeros(n):
    return [[F(0)]*n for _ in range(n)]


r = zeros(9)
for w, ket in [(24,{0:1}), (1,{3:1,1:1,7:F(1,4)}), (1,{6:1,2:1}),
               (F(1,8),{4:1}), (F(1,8),{8:1})]:
    for i, j in product(ket, repeat=2):
        r[i][j] += w*ket[i]*ket[j]
d = [1,F(1,2),F(1,2)]
T = [[r[i][j]*d[i%3]*d[j%3] for j in range(9)] for i in range(9)]
pt = zeros(9)
for a,b,c,e in product(range(3), repeat=4):
    pt[3*a+b][3*c+e] = T[3*a+e][3*c+b]
assert psd_rank(T) == 5 and psd_rank(pt) == 6
print("PPT certificate: exact ranks of state and partial transpose = 5 and 6")


def contract(m):
    return [[sum(w*T[3*c+b][3*a+e] for (a,c),w in m.items())
             for e in range(3)] for b in range(3)]


def tr(m):
    return sum(m[j][j] for j in range(len(m)))


beta = contract({(i,i):1 for i in range(3)})
g = contract({(1,1):1,(2,2):1})
x1 = contract({(1,0):1,(1,2):1})
x2 = contract({(2,0):1,(1,1):-1})
assert x1 == [[0,0,0],[F(5,8),0,0],[0,0,0]]
assert x2 == [[-1,0,0],[0,F(1,32),0],[F(1,2),0,0]]
assert beta == [[26,0,0],[0,F(19,64),0],[0,0,F(9,32)]]
Z = tr(beta)
assert tr(g) == 2+F(5,64) and Z == 26+F(37,64)
assert min(beta[j][j] for j in range(3)) > Z/100
q = sum(m[j][k]**2/beta[j][j] for m in (x1,x2)
        for j,k in product(range(3), repeat=2))
eta = (x1[1][0]**2/beta[1][1]+x2[2][0]**2/beta[2][2]-tr(g))/Z
assert (q-tr(g))/Z > eta == F(1385,290871)
print("Z =", Z, "  Q-g_* =", (q-tr(g))/Z, "  retained lower bound =", eta)
# Negative control: using the other orientation loses the gain.
q_wrong = sum(m[j][k]**2/beta[k][k] for m in (x1,x2)
              for j,k in product(range(3), repeat=2))
assert q_wrong < tr(g)
print("Swapping the inverse-marginal orientation fails, as expected.")
# The following homogeneous identities use small Gaussian integers.
count = 0
for a,b,c,e,f,h in product(range(-2,3), repeat=6):
    x,y,z = complex(a,b),complex(c,e),complex(f,h)
    u,v = y.conjugate()*(x+z), z.conjugate()*x-c*c-e*e
    assert (u*u.conjugate()+v*v.conjugate()).real == (
        (c*c+e*e+f*f+h*h)*(a*a+b*b+c*c+e*e))
    count += 1
print("Complex scalar identity:", count, "integer-coordinate tests")
assert 8*F(1,16)+F(1,2)==1
assert 2*8*F(1,16)==1 and 4*F(1,16)*128==32
L = 10**6
assert 260*L < 2**L and 2**L > 260
assert eta*L-448-916-1 > 3000
print("Certified capacity gain > 3000 times 2^(-1000000) bits per use")
