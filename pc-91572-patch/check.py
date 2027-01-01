"""Exact finite checks for PC-91572. Only Python 3.8+ standard library."""
from fractions import Fraction as F
from math import isqrt
from collections import defaultdict

D = F(14, 5)
J = 14
weights = [F(n, 1000) for n in [900, 752, 714, 644, 490]] + [F(0)]
costs = [3*weights[0], 1/weights[0]+2*weights[1]]
costs.extend(1/weights[i]+weights[1]+weights[i+1] for i in range(1, 5))
assert max(costs) <= D and D*D < 8
print("tree costs", *costs)

def polys():
    # Arrays of coefficients, ascending powers of t.
    yield [F(1)]
    a, b = [F(1)], [F(1), -2/D**2]
    for j in range(1, J+1):
        yield b
        c = [2*x for x in b] + [F(0)]
        for i, x in enumerate(b):
            c[i+1] -= 4*x/D**2
        for i, x in enumerate(a):
            c[i] -= x
        a, b = b, c

T = list(polys())

def transfer(m, n, s):
    # s=1: start a horizontal dimer at even i+j, s=-1: at odd.
    states = {(0, 0): 1}
    for j in range(1, n+1):
        for i in range(1, m+1):
            f = 1 << (i-1)
            new = defaultdict(int)
            for (mask, k), count in states.items():
                new[mask & ~f, k] += count
                if mask & f or k == J:
                    continue
                if j < n:
                    new[mask | f, k+1] += count
                if i < m and (-1)**((i+j)%2) == s and not mask & (2*f):
                    new[mask | (2*f), k+1] += count
            states = new
    assert all(mask == 0 for mask, k in states)
    Q = [(-1)**k * states[0, k] for k in range(J+1)]
    S = [m*n]
    for k in range(1, J+1):
        S.append(-2*k*Q[k]-sum(Q[i]*S[k-i] for i in range(1, k)))
    return [sum(x*y for x,y in zip(t,S)) for t in T]

def words(k):
    # Direct stack, root (0,0), statistics over all 2k moves.
    f = [0]*5
    def step(st, left, a, b, c, d):
        if not left and len(st) == 1:
            p, q = b-a, d-c
            assert p <= (k+1)//2 and q <= k
            for i,x in enumerate((1,p,q,p*q,(-1)**((a+c)%2)*(p%2)*(1-q%2))):
                f[i] += x
            return
        if len(st)>1:
            step(st[:-1], left, a,b,c,d)
        if left:
            i,j = st[-1]
            for u,v in [(i+(-1)**((i+j)%2), j), (i,j+1), (i,j-1)]:
                if (u,v) not in st:
                    step(st+[(u,v)], left-1, min(a,u),max(b,u),min(c,v),max(d,v))
    step([(0,0)], k, 0,0,0,0)
    return f

m, n = (J+1)//2, J
P = {(u,v,s): transfer(u,v,s)
     for u in [m, m+1] for v in [n, n+1] for s in [1,-1]}
W = list(map(words, range(6)))
coef = []
for j in range(J+1):
    def avg(u,v):
        return (P[u,v,1][j]+P[u,v,-1][j])/2
    a = avg(m,n)
    B = avg(m+1,n+1)-avg(m+1,n)-avg(m,n+1)+a
    S = m*B - avg(m,n+1)+a
    H = n*B - avg(m+1,n)+a
    C = a-m*n*B+n*S+m*H
    x,y = m+m%2, n+1-n%2
    E = (P[x,y,1][j]-P[x,y,-1][j])/2
    V = [B,S,H,C,E]
    coef.append(V)
    if j < len(W):
        assert V == [sum(t*w for t,w in zip(T[j], col)) for col in zip(*W)]
    r = (j+1)//2
    assert all(abs(u)<=v for u,v in zip(V,[1,2*r,2*j,4*r*j,(r+1)*(j+1)]))
    for (u,v,s), moments in P.items():
        assert moments[j] == u*v*B-v*S-u*H+C+s*(1-u%2)*(v%2)*E
print("words vs transfer through j=5. Transfer through j =",J)
for u,v in [(1,1),(2,1),(2,3),(3,2),(4,5),(5,6),(6,1),(2,7)]:
    for s in (1,-1):
        M = transfer(u,v,s)
        for j in range(min(J,2*u,v)+1):
            B,S,H,C,E = coef[j]
            assert M[j] == u*v*B-v*S-u*H+C+s*(1-u%2)*(v%2)*E
print("16 extra oriented patches, including equality cases, passed")

scale = 10**32
z = isqrt(221*scale**2)
lo, hi = F(z,scale), F(z+1,scale)
assert lo**2<=221<hi**2
L,U = [(v-5)/(v+5) for v in (lo,hi)]
assert 0<L<U<F(1,2)
def c_bounds(x):
    y = (x-5)/(x+15)
    w = 2*sum(y**k/k for k in range(1,81,2))
    return w, w+2*y**81/(81*(1-y*y))
def floor(x, scale=10**8):
    return x*scale//1
def show(x):
    return ("-" if x<0 else "")+str(abs(x)//10**8)+"."+str(abs(x)%10**8).zfill(8)

for i,name in enumerate(["h","s","t","corner","e"]):
    a,b = (c_bounds(lo)[0], c_bounds(hi)[1]) if i==0 else (F(0),F(0))
    for j in range(1,J+1):
        w = coef[j][i]*(1 if i in [1,2] else -1)/j
        a += w*(L if w>=0 else U)**j
        b += w*(U if w>=0 else L)**j
    error = [F(1,J+1),2,2,4*(J+2),4*(J+2)][i]*F(1,2**J)
    a,b = a-error,b+error
    print(name,show(floor(a)),show(-floor(-b)))
    if i in [1,2]:
        assert b<0
    if i==4:
        assert a>0
