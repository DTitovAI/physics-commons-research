"""Discriminant inequalities over the integers, then the even and mixed profile exhaustions."""
from pathlib import Path
from tempfile import TemporaryDirectory
from math import prod
from subprocess import run
from shutil import which
from hashlib import sha256
import sys

def H(j):
    return prod(i**i for i in range(1, j+1))

def cost(j):
    return j*(j-1) + (j-1)**2//4

def upper(n, G=4096):
    # r lies in [m*i/G, m*(i+1)/G]. V <= u/(4*m*G^2).
    # The external product uses the increasing right endpoint.
    m = n-1
    l = m*(m-1)//2
    off = 20*G*G if n >= 11 else 0
    best = 0
    for i in range(G):
        j = min(i+1, max(i, G//2))
        u = 4*n*m*m*j*(G-j)-off
        if u > 0:
            w = n*(i+1)*(G+m*(i+1))
            best = max(best, u**l * w**m)
    bot = (4*m*m*(m-1)*G**2)**l * (G**2)**m
    top = H(m)*best
    b = (top//bot).bit_length()
    assert 2**(b-1)*bot <= top < 2**b*bot
    return b

def quotient(n, d, c):
    k = n-d
    l = k*(k-1)//2
    assert H(k)*(n*(n-1))**l < 2**c * (4*k*(k-1))**l

def main():
    assert __debug__
    # Regression for the primitive-column counterexample (a local test, not a graph).
    t=[13,13]+[-2]*13
    y=[7,7]+[2]*13
    assert sum(t)==0 and [10+3*u for u in t]==[v*v for v in y]
    assert sum(v*v for v in y)==15*10 and 10%4==2
    for n in range(9,24,2):
        m = n-1
        b = upper(n)
        a = m*(m-1) + m*(m-2)//2
        print("n",n,"D < 2^",b,"unit threshold",a,"all-linked threshold",cost(n))
        assert b <= a
        if n <= 17:
            assert b <= cost(n)
    for n in range(7,28,2):
        m = n-1
        quotient(n, 1, cost(m))                   # regular
        if n <= 21:
            quotient(n, 1, cost(m-1))             # integral Perron root
        if 9 <= n <= 19:
            quotient(n, 2, cost(m-2))             # quadratic
        if 9 <= n <= 21:
            k = n-3
            quotient(n, 3, cost(k))               # omitted root removed
            quotient(n, 3, cost(k-1)+2*(k-1))     # even class
    print("discriminant inequalities passed")
    path = Path(__file__).resolve().with_name("profiles.cpp")
    print("profiles.cpp sha256",sha256(path.read_bytes()).hexdigest())
    sys.stdout.flush()
    with TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/"profiles")
        run([which("c++") or "c++","-std=c++17","-O3",str(path),"-o",exe],check=True)
        run([exe], check=True)
    print("profile checks passed")

if __name__ == "__main__":
    main()
