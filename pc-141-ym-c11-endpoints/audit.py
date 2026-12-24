"""Second calculation by explicit orthogonal projections on colour arrays."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
cert = run_path(str(Path(__file__).resolve().with_name("certificate.py")))
corner = cert["corner"]
targets = cert["targets"]
corners = cert["corners"]
check = cert["check"]


# A summand is a dictionary indexed by (i,alpha,j,beta).
def proj(A, pos, source, out):
    if not source:
        return dict(A)
    D = {}
    def add(k,x):
        D[k] = D.get(k,0)+x
    for h, v in A.items():
        i,j = h[pos:pos+2]
        def pair(l,m):
            return h[:pos]+(l,m)+h[pos+2:]
        if out in (0,5):
            if out == 5:
                add(h, v)
            if i == j:
                for l in range(3):
                    add(pair(l,l), (1 if out == 0 else -1)*v/3)
        else:
            add(h, v/2)
            add(pair(j,i), (1 if out in (3,4) else -1)*v/2)
    return {h:v for h,v in D.items() if v}


def basis(i,j):
    if i*j == 0:
        for u in range(3 if i else 1):
            for v in range(3 if j else 1):
                yield corners(i,j)[0], {(u,v):1}
    elif i == j:
        yield 1, {(l,l):1 for l in range(3)}
        for l in (0,1):
            yield 8, {(l,l):1,(2,2):-1}
        for l,m in product(range(3),repeat=2):
            if l != m:
                yield 8, {(l,m):1}
    else:
        s = 1 if i == 2 else -1
        for x,y in product(range(3),repeat=2):
            if x == y:
                yield 6*s, {(x,y):1}
            elif x < y:
                yield 6*s, {(x,y):1,(y,x):1}
                yield -3*s, {(x,y):1,(y,x):-1}


def dot(A,B):
    return sum(v*B.get(h,0) for h,v in A.items())


def audit():
    diag, allpairs = 0,0
    for i,j in product(range(3), repeat=2):
        basisij = list(basis(i,j))
        for s in (1,2):
            for x,y in product(targets(i,s),targets(j,s)):
                rows = []
                for k,X in basisij:
                    I = {(l,u,m,u):F(v) for (l,m),v in X.items() for u in range(3)}
                    img = proj(proj(I,0,i,x),2,j,y)
                    rows.append((k, X, img))
                for u,(k,X,A) in enumerate(rows):
                    for v,(h,Y,B) in enumerate(rows):
                        right = dot(X,Y)*corner(i,j,x,y,k) if k == h else 0
                        check(dot(A,B) == right, (i,j,x,y,k,u,v))
                        diag += (u==v)
                        allpairs += 1
    print('explicit colour check: diagonal', diag, 'all entries', allpairs)


if __name__ == '__main__':
    audit()
