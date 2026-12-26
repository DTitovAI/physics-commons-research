"""Exact finite audits of the construction. Standard library, no network."""
from math import comb
from itertools import product
from fractions import Fraction

def parameters(d, height):
    D, T = d+1, 8*6**d
    U = 2*T*T*6**d
    C = 4*D*2**D*U
    X = height
    while True:
        J = (C*X-1).bit_length()
        K = 1 << J
        P = D*X + J*sum(2**s-1 for s in range(1,D+1))
        # Multiply (3) by 2 K^(D-r) before comparing.
        for r in range(1,D):
            lhs = sum(comb(s,r)*(U*X**(s+1)*K**(D-s)
                      +(2**s-1)*((K**r-1)//(2**r-1))*K**(D-r))
                      for s in range(r+1,D+1))
            if 2*lhs > X**(r+1)*K**(D-r):
                break
        else:
            if P <= T*X:
                return D, X, T*X, J, P
        X *= 2

def drive(a, par):
    D,X,t,J,P = par
    d, K = D-1, 2**J
    assert a[0] == 1 and len(a) == D
    A = [sum(a[i]*comb(d-i,j-i)*(3*X)**(j-i) for i in range(j+1))
         for j in range(D)] + [0,0]
    u = K+P+3*X+1
    n, M = u-3*X, u+P+2*t
    left = [A[r+1]-2*t*A[r]+t*t*A[r-1] for r in range(1,D+1)]
    h = {}
    for s in range(D,0,-1):
        for j in range(J,-1,-1):
            k = 2**j
            cap = X if j == J else 2**s-1
            count = left[s-1] // k**s
            assert 0 <= count <= cap <= u-k
            h[s,k] = count
            if not count:
                continue
            for r in range(1,s+1):
                left[r-1] -= count*comb(s,r)*k**r
        assert min(left) == 0
    assert not any(left)
    b = P-sum(h.values())
    reserve = 2*t-A[1]-b
    assert 0 <= b <= P and 0 <= reserve <= 2*t
    # Directly evaluate core conditionals, using the original unshifted input.
    # After multiplying by y^D the degree is D+1. Use D+2 distinct colours.
    for y in range(M+1,M+D+3):
        q = u+y
        count = (q-u-b-reserve)*y**D
        for (s,k),number in h.items():
            if number:
                count += number*((y+k)**s-y**s)*y**(D-s)
        direct = sum(a[i]*(q-n)**(d-i) for i in range(d+1))
        assert count == (y-t)**2*direct
    return n, M+1+(2*K-1)*D*(D+1)//2

def actual(a):
    # Enumerate partitions into independent sets, with ordered first occurrences.
    adj = []
    for i in range(4*a+1):
        if i < 3*a:
            adj.append(set(range(i)))
        elif i < 4*a:
            adj.append(set(range(2*a,i)))
        else:
            adj.append(set(range(2*a)) | set(range(3*a,4*a)))
    coeff = [0]*(len(adj)+1)
    lab = []
    def visit(k):
        i = len(lab)
        if i == len(adj):
            coeff[k] += 1
            return
        forbidden = {lab[j] for j in adj[i]}
        for c in range(k+1):
            if c not in forbidden:
                lab.append(c)
                visit(max(k,c+1))
                lab.pop()
    visit(0)
    for q in range(len(coeff)):
        term, total = 1,0
        for k,w in enumerate(coeff):
            total += w*term
            term *= q-k
        expected = (q-2*a)**2 + a*a
        for j in range(3*a):
            expected *= q-j
        for j in range(1,a):
            expected *= q-2*a+j
        assert total == expected

def small_counts():
    # Count extensions of a single clique before and after recovering one colour.
    for k in range(1,6):
        for y in range(1,8):
            ordinary = comb(y+k-1,k)
            special = comb(y+k,k)
            for s in range(1,7):
                assert Fraction(special**s,ordinary**s) == (1+Fraction(k,y))**s

if __name__ == '__main__':
    assert __debug__
    small_counts()
    print("PASS conditional count ratios, k=1..5, y=1..7, s=1..6")
    total = 0
    for d in range(1,6):
        for H in (1,3):
            par = parameters(d,H)
            shapes = set()
            for signs in product((-1,0,1),repeat=d):
                a = [1]+[e*H**j for j,e in enumerate(signs,1)]
                shapes.add(drive(a,par))
                total += 1
            assert len(shapes) == 1
    print("PASS",total,"polynomials with a_j in {-H^j,0,H^j}, d=1..5 and H=1,3")
    for a in range(1,5):
        actual(a)
    print("PASS independent-set enumeration of the 4a+1 vertex examples, a=1..4")
