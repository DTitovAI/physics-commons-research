"""Exhaust small lists, test rounding and reconstruction using integer units."""
from itertools import combinations_with_replacement
from bisect import bisect_left
from random import Random


def check(ys):
    n = len(ys)
    m = n.bit_length()-1
    assert n == 2**m
    divisor = 1 << (((m-1).bit_length()+1)//2)
    assert m <= divisor**2 < 4*m
    unit = n*divisor
    f = [unit*bisect_left(ys, y) for y in range(n+1)]
    rows = [(a, a+r) for r in [2**i for i in range(m+1)] for a in range(0,n,r)]
    assert len(rows) == 2*n-1

    def row(g, a, b):
        step = (b-a)*unit
        return [max(0,min(g[b],x+step)-max(g[a],x))
                for x in range(0,n*unit,step)]

    for a,b in rows:
        raw = [0]*(n//(b-a))
        for x,y in enumerate(ys):
            if a <= y < b:
                raw[x//(b-a)] += unit
        assert raw == row(f,a,b)

    old = set()
    for j in range(m+1):
        k = n >> j
        e = k*unit//divisor
        internal, leaves, bits = set(), [], []

        def encode(a,b):
            w = (f[b]-f[a])//unit
            h = b-a
            if h == 1 or w**3*h <= k**4:
                bits.append(0)
                leaves.append((a,b))
                return
            bits.append(1)
            internal.add((a,b))
            mid = (a+b)//2
            z = f[mid]//e - (f[a]//e + f[b]//e)//2
            assert 2*e*abs(z) <= 6*e+abs(2*f[mid]-f[a]-f[b])
            binary = bin(abs(z)+1)[2:]
            bits.extend([int(z<0)] + [1]*len(binary) + [0] + list(map(int,binary)))
            encode(a,mid)
            encode(mid,b)

        encode(0,n)
        assert old <= internal
        for a,b in internal-old:
            h = b-a
            assert ((f[b]-f[a])//unit)**3*h <= (2*k)**4
            assert sum(l<=a and b<=r for l,r in internal-old) <= 4
        old = internal
        seq = iter(bits)
        p, q = [0]*(n+1), [0]*(n+1)
        q[n] = n*unit

        def decode(a,b):
            if next(seq):
                negative = next(seq)
                digits = 0
                while next(seq):
                    digits += 1
                integer = 0
                for _ in range(digits):
                    integer = 2*integer + next(seq)
                mid = (a+b)//2
                z = (1-integer) if negative else (integer-1)
                q[mid] = e * ((q[a]//e + q[b]//e)//2 + z)
                decode(a,mid)
                decode(mid,b)
            else:
                assert q[a] == f[a]//e*e and q[b] == f[b]//e*e
                for x in range(a,b+1):
                    p[x] = (f[a]*(b-x)+f[b]*(x-a))//(b-a)
                    q[x] = (q[a]*(b-x)+q[b]*(x-a))//(b-a)
                    assert 0 <= p[x]-q[x] < e

        decode(0,n)
        assert next(seq,None) is None
        if j==m:
            assert p == q == f
        if not j:
            assert p == q == [x*unit for x in range(n+1)]
        coarse, fine = 0, 0
        for a,b in rows:
            delta = sum((u-v)**2 for u,v in zip(row(p,a,b),row(q,a,b)))
            assert delta <= min(4*e**2, (b-a)*unit*(p[b]-p[a]+q[b]-q[a]))
            if (a,b) in internal:
                coarse += delta
            else:
                assert sum(l<=a and b<=r for l,r in leaves) == 1
                fine += delta
        assert coarse <= 4*e**2*len(internal)
        assert fine <= 12*e*n*unit


def intersect_rows():
    # d=3 lists in the 4-cube. Hold one list fixed while changing the other.
    n = 4
    lists = list(combinations_with_replacement(range(n),n))
    fs = [[bisect_left(row,y) for y in range(n+1)] for row in lists]
    count = 0
    for zs, h in zip(lists,fs):
        for r in (1,2,4):
            pieces = [(max(c,h[b]),min(c+r,h[b+r]))
                      for c in range(0,n,r) for b in range(0,n,r)]
            for a in range(0,n,r):
                def coefficients(f):
                    return [max(0,min(y,f[a+r])-max(x,f[a])) for x,y in pieces]
                vals = list(map(coefficients,fs))
                for ys, f, u in zip(lists,fs,vals):
                    raw = [0]*len(pieces)
                    for x,y in enumerate(ys):
                        if a <= y < a+r:
                            raw[(x//r)*(n//r)+zs[x]//r] += 1
                    assert raw == u
                    for g,v in zip(fs,vals):
                        e = max(abs(f[i]-g[i]) for i in (a,a+r))
                        s = f[a+r]-f[a]+g[a+r]-g[a]
                        assert sum((x-y)**2 for x,y in zip(u,v)) <= min(4*e*e,r*s)
                        count += 1
    return count


def area_and_tents():
    # Column interpolation uses signed edge lengths, here in eighths.
    for a in range(8*7+1):
        for b in range(8*7+1):
            gradient = [max(0,min(8,a-j))-max(0,min(8,b-j)) for j in range(0,8*7,8)]
            assert sum(gradient) == a-b
            assert sum(x*x for x in gradient) <= 8*abs(a-b)
    # Worst margins after all later generations, rounding, and column traversal.
    from fractions import Fraction as F
    for i in range(2,20):
        r = 1 << i
        tail = F(8*r,15)
        assert 4*r-tail-1 >= 2*r and 8*r+tail+F(13,8) <= 10*r
        assert -4*r+tail+F(13,8) < 0
        assert F(3*256*r,32) - 11*r > 1
    print("Interpolation tests:", 57**2, "tent scales:", 18)


if __name__ == '__main__':
    assert __debug__, "run without -O"
    for n in (2,4,8):
        count = 0
        for ys in combinations_with_replacement(range(n),n):
            check(ys)
            count += 1
        print("N =", n, "all monotone lists:", count)
    rng = Random(91688)
    for n in (16,32,64,128):
        cases = [[v]*n for v in (0,n//2-1,n//2,n-1)]
        cases.extend([list(range(n)), [n//2-1]*(n//2)+[n//2]*(n//2)])
        for _ in range(12):
            cases.append(sorted(rng.randrange(n) for i in range(n)))
        for ys in cases:
            check(ys)
        print("N =", n, "additional lists:", len(cases))
    print("Exact coefficients, split order, code reconstruction, row and rounding bounds verified.")
    print("Three-dimensional row comparisons:", intersect_rows())
    area_and_tents()
    print("Finite tests only. The scale-uniform estimate is analytic.")
