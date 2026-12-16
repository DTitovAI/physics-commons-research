"""Exact finite checks of algebraic steps. No circuit or phase oracle."""
from itertools import combinations_with_replacement, product
from math import prod

def radical(m,A,D):
    return sum(all(sum(x*y for x,y in zip(row,v)) % D == 0 for row in A)
               for v in product(*(range(t) for t in m)))

def split(m,A,D,p,brute=True):
    # Values in multiples of 1/D, all m_i powers of p.
    initial = prod(m)
    target = radical(m,A,D) if brute else None
    removed = 1
    pivots = []
    while m:
        assert all((a*m[i]) % D == 0 and (a*m[j]) % D == 0
                   for i,row in enumerate(A) for j,a in enumerate(row))
        def unit(i,j):
            return m[i] == m[j] and (A[i][j]//(D//m[i])) % p != 0
        pivot = next(([i] for i in range(len(m)) if unit(i,i)),None)
        if pivot is None:
            pivot = next(([i,j] for i,j in combinations_with_replacement(range(len(m)),2)
                          if i<j and unit(i,j)),None)
        if pivot is None:
            break
        pivots.append(len(pivot))
        remove = [m[i] for i in pivot]
        removed *= prod(remove)
        # Solve for the orthogonal lift of each unremoved generator by search.
        keep = [i for i in range(len(m)) if i not in pivot]
        lifts = []
        for k in keep:
            choices = []
            for v in product(*(range(t) for t in remove)):
                if all((A[i][k]+sum(a*A[i][j] for j,a in zip(pivot,v)))%D == 0
                       for i in pivot):
                    choices.append(v)
            assert len(choices)==1
            w = [0]*len(m)
            w[k] = 1
            for i,c in zip(pivot,choices[0]):
                w[i] = c
                assert (c*m[k])%m[i] == 0
            lifts.append(w)
        A = [[sum(a*b for a,b in zip(A[k],w)) % D for w in lifts] for k in keep]
        assert all(A[i][j]==A[j][i] for i,j in combinations_with_replacement(range(len(A)),2))
        m = [m[i] for i in keep]
    assert initial == removed*prod(m)
    r = radical(m,A,D)
    if brute:
        assert r == target
    for t in set(m):
        assert p**m.count(t) <= r * p**sum(u>t for u in m)
    return pivots,prod(m),r

def enumerate_mixed(m,p):
    inds = list(combinations_with_replacement(range(len(m)),2))
    D = max(m)
    k = double = leftover = 0
    for entries in product(*(range(0,D,D//min(m[i],m[j])) for i,j in inds)):
        A = [[0]*len(m) for i in m]
        for (i,j),v in zip(inds,entries):
            A[i][j]=A[j][i]=v
        pivots,rem,rad = split(list(m),A,D,p)
        double += 2 in pivots
        leftover += rem>rad
        k += 1
    print('orders',m,'tables',k,'two-coordinate pivot',double,
          'remainder larger than radical',leftover)
    return k,double,leftover

def intervals():
    for p,D in [(2,4),(3,9)]:
        for l in range(1,25):
            A = [[int(abs(i-j)==1) for i in range(l)] for j in range(l)]
            steps,rem,rad = split([D]*l,A,D,p,brute=False)
            assert rem == rad == D**(l%2) and rad<=D**2
        print('nearest-neighbor interval',D,'lengths 1 through 24 verified')

def residue():
    # C=(Z/4)^2 with t swapping the coordinates. b=3 works, b=2 fails.
    def obs(vec):
        return tuple(sum(vec[j::2]) % 4 for j in (0,1))
    for b in (2,3):
        failures = 0
        for g in product(range(4),repeat=2*b):
            y = [0]*(4*b)
            z = [0]*4
            for k in range(2):
                y[b*k] += g[b*k]
                z[k] = g[b*k]
                for j in range(1,b):
                    y[b*k+j] = g[b*k+j]
                    y[b*(k+j)] -= g[b*k+j]
            failures += obs(y)!=obs(z)
        print('block',b,'residue mismatches',failures,'of',4**(2*b))
        assert (failures==0)==(b==3)
    for p in (2,3):
        D=p*p
        # (p,t-1) modulo its square. The values f(1)/p, f'(1) mod p
        # distinguish the first-order directions.
        pairs = set()
        for a,b,c in product(range(D),repeat=3):
            if (a+b+c)%p == 0:
                pairs.add((((a+b+c)%D)//p,(b+2*c)%p))
        assert len(pairs)==D
        print('nonfree test p',p,'first-order classes',len(pairs))

if __name__=='__main__':
    totals = [enumerate_mixed(m,p) for p,m in
              [(2,(2,4,4)),(2,(2,4,8)),(3,(3,3,9)),(2,(2,2,2,2))]]
    assert all(sum(col)>0 for col in zip(*totals))
    intervals()
    residue()
    print('Finite algebra checks passed.')
