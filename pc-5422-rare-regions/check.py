"""Independent scalar checks. Uses only the Python standard library."""
from math import ceil, comb, floor, pi, sqrt, factorial
from fractions import Fraction as F

def insertion():
    # Verify combinatorial factors in the lower volume for insertion at protected sites.
    tested=0
    for n in range(1,30):
        for m in range(2,32):
            for j in range(1,m+1):
                q=F(comb(m,j)*comb(n+j,j)*factorial(j),factorial(n+j))
                assert q==F(comb(m,j),factorial(n))
                assert comb(m,j)*j**j>=m**j
                tested+=1
    print('labeled/unlabeled insertion counts',tested)

def constants():
    # R<=L, lambda=4pi/R. Worst lattice over-count from a box.
    u=F(1,4)
    assert (1+u)*125/(1-u)==F(625,3)
    for j in range(100,2001):
        x=F(j,100)
        assert (2*floor(2*x)+1)**3 <= 125*x**3
    for m in range(1,30):
        assert (4*m)**3-(2*m)**3==56*m**3
    for k in range(5,2000):
        # length-two chords form either one cycle or two equal cycles
        matching=k//2 if k%2 else 2*((k//2)//2)
        assert matching>=F(k,3)
    print('Fourier volume multiplier 625/3, shell counts, offset-two matching passed')

def example():
    f=0.34
    g=0.006
    w=2*pi*f
    half=w*g/2
    radius=pi*sqrt(2/3)/half
    m=floor(sqrt(3)*pi/(10*half))+1
    assert m==85 and 400<radius<401
    assert sqrt(3)*pi/(10*m)<half<=sqrt(3)*pi/(10*(m-1))
    print('illustrative w, half width',format(w,'.9f'),format(half,'.9f'))
    print('air radius threshold in a',format(radius,'.6f'))
    print('uniform m^3 mesh, side 10a, first sufficient m for mesh error alone',m)

insertion()
constants()
example()
