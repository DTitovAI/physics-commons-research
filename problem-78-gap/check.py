"""Integer certificates for the gap above 512. Python >= 3.9, no optimizer."""
from fractions import Fraction as F
from itertools import product, permutations, combinations, combinations_with_replacement
from pathlib import Path
from math import comb as C
import json


def require(v):
    if not v:
        raise ValueError('certificate rejected')


def caps():
    g = lambda j: j * (j-1) * (j-3) * (j-4)
    require(all(g(j) >= 0 for j in range(9)))
    require(F(512*sum(C(8,j)*3**(8-j)*g(j) for j in range(9)), 4**8*g(8)) == F(7,5))
    for d, den, total in ((1,210,336),(2,150,276)):
        n = 8-d
        e = 0
        for i in range(n+1):
            for j in range(d+1):
                for k in range(d-j+1):
                    p = (1-j-k)*(C(i,2)-3*C(i,3))+6*C(i,4)
                    if d == 2:
                        p += i*j*k+C(i,2)*(C(j,2)+C(k,2)-j*k)
                    require(p >= den * int(i == n and max(j,k) == d))
                    e += C(n,i)*3**(n-i)*C(d,j)*C(d-j,k)*2**(d-j-k)*p
        require(F(512*e,4**8) == total < 2*den)
    cap3 = 0
    for i in range(4):
        for j in range(6):
            term = C(i,2)*(3-2*j+C(j,2)) + C(i,3)*(6*j-9)
            require(term >= 30*int(i==3 and j==5))
            cap3 += C(3,i)*3**(3-i)*C(5,j)*term
    require(F(512*cap3,30*4**3*2**5)==F(16,5))
    print("Three fixed sites, five binary tests:", F(16,5))
    print("Point and two-word caps:", F(7,5), F(336,210), F(276,150))
    for n,w,a,coef,den,target in (
            (8,2,0,[5,-4,3,-2,1],15,F(64,5)),
            (6,2,0,[1,-1,1,-1,1],5,F(96,5)),
            (7,2,1,[0,3,-4,3],42,8),
            (6,2,2,[3,-2,1],6,4),
            (6,3,2,[6,-3,1],3,10)):
        def poly(j):
            return sum(z*C(j,k) for k,z in enumerate(coef))
        require(len(coef)-1+a <= 4 and n+a <= 8)
        require(all(poly(j) >= den*int(j == n) for j in range(n+1)))
        ex = F(512, 4**a*den)*sum(c*C(n,k)*F(w,4)**k for k,c in enumerate(coef))
        require(ex == target)
        print("Box, fixed sites, remaining tests, alphabet, cap:",a,n,w,ex)


P = list(permutations(range(4)))
# A coordinate specifies the four right symbols, for the four right vertices.
def shapes():
    for g in combinations_with_replacement(range(24),5):
        if g[0]:
            break
        if all(len(set(r)) >= 3 and max(r.count(s) for s in range(4)) <= 2
               for r in zip(*(P[k] for k in g))):
            yield g


def orbit(g):
    for swap in (False,True):
        cols = [P[k] for k in g]
        if swap:
            cols = [tuple(r.index(i) for i in range(4)) for r in cols]
        for p in P:
            for q in P:
                yield tuple(sorted(P.index(tuple(q[r[k]] for k in p)) for r in cols))


def coords():
    # Columns in the LP have suffix words in ordinary lexicographic order.
    out = []
    for a in range(4):
        for T in combinations(range(5),4-a):
            out.append((a,T))
    return out


def evaluations():
    B = coords()
    for y in product(range(4),repeat=5):
        offset = 0
        idx = [[],[],[],[]]
        for a,T in B:
            code = sum(y[j]*4**k for k,j in enumerate(T))
            idx[a].append(offset+code)
            offset += 4**len(T)
        require(offset == 2100)
        yield y,idx


def validate(g,s,rows):
    w = [0]*2100
    for k,c in s.items():
        require(0 <= int(k) < len(w) and type(c) is int)
        w[int(k)] = c
    # Integrated mass of basis (a,T,z) under uniform four-coordinate marginals
    total = 0
    start = 0
    for a,T in coords():
        end = start+4**len(T)
        total += 2*C(3,a)*sum(w[start:end])
        start = end
    fiber = {}
    for y,idx in rows:
        h = [sum(w[k] for k in I) for I in idx]
        values = [sum(C(i,a)*h[a] for a in range(i+1)) for i in range(4)]
        require(min(values[:3]) >= 0)
        fiber[y] = values[3]
    L = [(i,)*5 for i in range(4)]
    # During discovery the suffix index used the first letter as least significant.
    R = list(zip(*(P[k] for k in reversed(g))))
    require(len(set(L+R)) == 8)
    slack = min(2*sum(fiber[v] for v in side)-total for side in (L,R))
    require(slack > 0)
    return slack


def main():
    caps()
    cert = json.loads(Path(__file__).with_name('separating.json').read_text())
    todo = set(shapes())
    n = len(todo)
    require(all(tuple(g) in todo for g,w in cert))
    rows = list(evaluations())
    margins = []
    for g,w in cert:
        margins.append(validate(g,w,rows))
        todo.difference_update(orbit(g))
    require(not todo)
    print("Normalized shapes, witnesses, uncovered:",n,len(cert),len(todo))
    print("Pointwise nonnegativity checks:",len(cert)*3*len(rows))
    print("Strict endpoint checks:",2*len(cert),"smallest integer slack:",min(margins))
    print("PASS. Written deductions, including the excess argument, are separate.")


if __name__ == '__main__':
    main()
