"""Finite checks for the current bounds. Python 3 standard library, no random inputs."""
from fractions import Fraction as F
from itertools import product, combinations_with_replacement

def heights(q):
    h = [0]
    for a in q:
        h.append(h[-1]-a)
    return h

def jump(q, i, c):
    n = len(q)
    x = list(q)
    if i == 0:
        x[0] += (x[0] < c)
    elif i == n:
        x[-1] -= (x[-1] > 0)
    elif q[i-1] > q[i]:
        x[i-1] -= 1
        x[i] += 1
    return tuple(x)

def step(h, i, c):
    y = h.copy()
    if i == 0:
        y[0] += (h[0]-h[1] < c)
    elif i == len(y)-1:
        y[-1] += (h[-1] < h[-2])
    else:
        y[i] += (2*h[i] < h[i-1]+h[i+1])
    return y

def local(n, c):
    states = list(product(range(c+1),repeat=n))
    pairs = 0
    for i in range(n+1):
        table = []
        for q in states:
            a, b = heights(q), heights(jump(q,i,c))
            b = [v+int(i == 0 and q[0] < c) for v in b]
            assert b == step(a,i,c)
            flip = lambda h:[v-c*j for j,v in enumerate(reversed(h))]
            assert flip(b) == step(flip(a),n-i,c)
            for j in range(min(q)+1):
                if i != n:  # baseline does not commute with the finite exit
                    assert jump(tuple(x-j for x in q),i,c-j) == tuple(x-j for x in jump(q,i,c))
            table.append((a,b))
        for a,b in table:
            for x,y in table:
                shift = max(v-w for v,w in zip(a,x))
                assert all(v <= w+shift for v,w in zip(b,y))
                pairs += 1
    return pairs

def solve(A):
    m = len(A)
    for i in range(m):
        j = next(j for j in range(i,m) if A[j][i])
        A[i],A[j] = A[j],A[i]
        pivot = A[i][i]
        A[i] = [v/pivot for v in A[i]]
        for j in range(m):
            if i != j and A[j][i]:
                A[j] = [x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return [row[-1] for row in A]

def finite(n,c,alpha,beta):
    # Independent exact stationary solve, then fixed-step uniformization.
    states = list(product(range(c+1),repeat=n))
    m = len(states)
    idx = {q:i for i,q in enumerate(states)}
    rates = [alpha]+[F(1)]*(n-1)+[beta]
    total = sum(rates)
    G = [[F(0)]*m for _ in states]
    transitions = [[] for _ in states]
    for i,q in enumerate(states):
        for z,rate in enumerate(rates):
            j = idx[jump(q,z,c)]
            G[j][i] += rate
            G[i][i] -= rate
            transitions[i].append((j,rate/total))
    pi = solve([row+[F(0)] for row in G[:-1]]+[[F(1)]*(m+1)])
    assert min(pi) >= 0 and sum(pi) == 1
    assert all(sum(x*y for x,y in zip(pi,row)) == 0 for row in G)
    J = alpha*sum(p for p,q in zip(pi,states) if q[0]<c)
    assert J == beta*sum(p for p,q in zip(pi,states) if q[-1]>0)
    for z in range(1,n):
        assert J == sum(p for p,q in zip(pi,states) if q[z-1]>q[z])
    templates = {(j,)*n for j in range(c+1)}
    templates.update(tuple(l-(i+phase)%2 for i in range(n))
                     for l in range(1,c+1) for phase in range(2))
    bounds = []
    K = 23
    for x in sorted(templates):
        dist = {idx[x]:F(1)}
        accepted = F(0)
        for _ in range(K):
            nxt = {}
            for i,p in dist.items():
                if states[i][0] < c:
                    accepted += p*alpha/total
                for j,w in transitions[i]:
                    nxt[j] = nxt.get(j,0) + p*w
            dist = nxt
        lo = hi = accepted
        for i,p in dist.items():
            adj = [b-a for a,b in zip(heights(x),heights(states[i]))]
            lo += p*min(adj)
            hi += p*max(adj)
        bounds.append((lo*total/K,hi*total/K))
    L = max(a for a,b in bounds)
    U = min(b for a,b in bounds)
    assert L <= J <= U
    print(n,c,alpha,beta,len(bounds),J,round(float(L),6),round(float(U),6))
    return len(bounds)

def minmax(c):
    seq = [(0,)+x for x in combinations_with_replacement(range(5),c)]
    for x in seq:
        a = x[::-1]
        for b in seq:
            low = max(min(a[i-1],b[i]) for i in range(1,c+1))
            up = min(max(a[i],b[i]) for i in range(c+1))
            assert low == up
    return len(seq)**2

if __name__ == '__main__':
    print('Ordered height tests (least vertical shift)',
          sum(local(n,c) for n in range(1,5) for c in range(1,5) if (1+c)**n <= 256))
    print('Monotone array pairs including ties',sum(minmax(c) for c in range(1,8)))
    print('N c alpha beta templates exact_J lower upper (bounds rounded for display)')
    print('Exact block tests',sum(finite(n,c,a,b) for n,c in [(1,2),(2,3),(3,2),(3,3),(4,2)]
          for a,b in [(F(1),F(1)),(F(2,7),F(4,5)),(F(1,3),F(1,3)),(F(1),F(1,4))]))
