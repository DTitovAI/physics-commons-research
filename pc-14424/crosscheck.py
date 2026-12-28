"""Small witness and independent algebra checks. Standard Python >=3.9."""
from itertools import combinations
from math import comb, prod
import sys
from functools import lru_cache
from hashlib import sha256

if not __debug__:
    raise SystemExit("Assertions are required.")

R = [(1,13,23,27,3), (2,11,21,28,3), (5,10,16,31,3), (3,4,8,15,2)]
S = [(6,11,23,26,3), (13,14,17,18,1), (4,9,21,24,2), (2,15,19,30,1),
     (4,7,24,27,3), (5,21,22,23,3), (5,11,23,25,1), (5,10,18,30,1),
     (5,9,10,23,2), (4,5,22,24,1)]


def weight(x):
    return bin(x).count("1")


def transpose(M):
    return [sum(((a >> j) & 1) << i for i, a in enumerate(M)) for j in range(len(M))]


def walsh(n):
    assert n & (n-1) == 0
    return [sum((weight(i & j) % 2) << j for j in range(n)) for i in range(n)]


def switched(M, moves):
    a = M[:]
    for i, j, k, l, code in moves:
        assert a[i] ^ a[j] ^ a[k] ^ a[l] == 0
        flip = 0
        for v in range(32):
            bit = ((a[i] ^ a[j]) >> v) & 1
            bit += 2*(((a[i] ^ a[k]) >> v) & 1)
            if bit == code:
                flip |= 1 << v
        for t in (i,j,k,l):
            a[t] ^= flip
    return a


def normalized(M):
    n = len(M)
    assert M[0] == 0 and all(x % 2 == 0 and 0 <= x < (1 << n) for x in M)
    assert all(weight(x ^ y) == n//2 for x, y in combinations(M, 2))


def seed():
    D = walsh(32)
    B = switched(D, R)
    C = transpose(switched(transpose(D), S))
    A = transpose(switched(transpose(B), S))
    for J in (A,B,C,D):
        normalized(J)
    for i in range(32):
        for j in range(32):
            assert weight(A[i] ^ C[j]) == weight(B[i] ^ D[j])
    return A,B,C,D


def type_counts(M):
    A,B,C,D = M
    rows = [x | (y << 32) for x,y in zip(A+C, B+D)]
    E, F = [0]*4, [0]*5
    T = set()
    for a,b,c in combinations(range(64), 3):
        if weight(rows[a] & rows[b] & rows[c]) % 2:
            T.add((a,b,c))
            E[sum(x >= 32 for x in (a,b,c))] += 1
    for four in combinations(range(64), 4):
        if all(z in T for z in combinations(four, 3)):
            F[sum(x >= 32 for x in four)] += 1
    return E,F


def evaluate(co, x):
    return sum(a*x**i for i,a in enumerate(co))


def lift(M, L):
    A,B,C,D = M
    W = walsh(L)
    rows = []
    for u in range(L):
        for i in range(32):
            blocks = [(A if not u else C)[i]]
            for v in range(1,L):
                y = (B if not u else D)[i]
                if (W[u] >> v) & 1:
                    y ^= (1 << 32)-1
                blocks.append(y)
            rows.append(sum(x << (32*v) for v,x in enumerate(blocks)))
    return rows


def small_test(M):
    # Evaluate X+Y directly and via odd triples, on the seed and transposes.
    n = len(M)
    t = {u:weight(M[u[0]] & M[u[1]] & M[u[2]]) for u in combinations(range(n),3)}
    x = sum(comb(v,3) for v in t.values())
    e = sum(v % 2 for v in t.values())
    y = f = 0
    for a,b,c,d in combinations(range(n),4):
        q = weight(M[a] & M[b] & M[c] & M[d])
        p = [t[z] for z in combinations((a,b,c,d),3)]
        f += all(u % 2 for u in p)
        y += prod(p) - q*sum(i*j for i,j in combinations(p,2))
        y += 2*q*sum(p) + 3*q*q-6*q
    assert e % 2 == 0 and (x+y-e//2-f) % 2 == 0


def permanent(M):
    @lru_cache(None)
    def step(i, mask):
        if not mask:
            return 1
        return sum((1-2*((M[i] >> j) & 1))*step(i+1, mask ^ (1 << j))
                   for j in range(len(M)) if mask >> j & 1)
    return step(0,(1 << len(M))-1)


def main():
    M = seed()
    for X in M:
        small_test(X)
        small_test(transpose(X))
    E,F = type_counts(M)
    et,ft = type_counts(tuple(transpose(M[i]) for i in (0,2,1,3)))
    print("type coefficients E, F", E, F)
    print("transpose E, F", et, ft)
    assert evaluate(E,-1) == 8 and sum(F) == 8521
    assert evaluate(et,-1) == 0 and sum(ft) == 8777
    for L in (8,16,32,64,128):
        e,f = evaluate(E,L-1),evaluate(F,L-1)
        assert (e//2+f) % 2 == 1
        assert (evaluate(et,L-1)//2+evaluate(ft,L-1)) % 2 == 1
        print("order E F invariant",32*L,e,f,(e//2+f)%2)
    # Compare to a separate, literal count on the order-1024 matrix.
    H = lift(M,32)
    normalized(H)
    digest = sha256("".join(format(x,"01024b")[::-1]+"\n" for x in H).encode()).hexdigest()
    assert digest == "b149919676a105a67c2e8a729259d17e4d1d3c3e578487a55a47bc05ce981873"
    assert (evaluate(E,31),evaluate(F,31)) == (38341896,271904701)
    print("order 1024 Gram and independent count matched",digest)
    for n in (4,8,16):
        p = permanent(walsh(n))
        assert (abs(p) & -abs(p)) == 1 << (n-1)
        print("small direct permanent",n,p)
    print("All finite seed checks passed.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--literal"]:
        for x in lift(seed(), 32):
            print(format(x,"01024b")[::-1])
    else:
        assert len(sys.argv) == 1
        main()
