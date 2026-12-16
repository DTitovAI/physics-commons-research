"""Try to break the reconstruction with coincidences and arbitrarily close frequencies."""
from fractions import Fraction as F
from math import floor, sqrt, pi, sin
from check import offsets
def dynamic():
    # For any finite prefix, 2^j odd progressions emulate the single progression at 1.
    J = 16
    H = 2**J
    a = [0]*(H+1)
    b = [0]*(H+1)
    for j in range(J+1):
        P = 2**j
        for k in range(1,H//P+1):
            b[P*k] += 1
            a[P*k] += k%2
    assert set(a[1:]) == {1} and b[H] == J+1
    for C in range(1,4):
        s = sum(b[H-k] for k in range(1,C+1))
        # symmetry of the valuations about H for 0<k<H
        assert b[H] > 2*s
    print('dyadic prefix',H,'visible multiplicity',1,'all-orbit peak',b[H],'fails window bound up to radius 3')

def tail():
    cases=0
    for H in (F(1,5),F(3,2),F(13)):
        for C in (F(1,2),F(1),F(13,4)):
            for P in (F(1,2),F(13,7),F(17)):
                for J in (1,7,22,109):
                    ctr = sum(offsets(j*H/P,C/P) for j in range(1,J+1) if j*H>C)
                    direct = sum(0<abs(k*P-j*H)<=C for k in range(1,floor((J*H+C)/P)+1)
                                 for j in range(max(1,1+floor(C/H),-floor(-(k*P-C)/H)),
                                                1+min(J,floor((k*P+C)/H))))
                    assert ctr == direct <= (1+floor(2*C/H))*(J*H+C)/P
                    cases+=1
    print('double counting and truncated tails',cases)
def irrational():
    P = sqrt(2)
    for T in (100000,):
        c = 0.31
        m = sum(floor(t*P+c)-floor(t*P-c) for t in range(1,T+1))/T
        assert abs(m-2*c) < 1e-3
    # No uniform rate in xi. Two exponentials can look identical on a finite record.
    a=1e-9
    assert sin(pi*a*100)/(pi*a*100)>.999999
    print('irrational near-hit average',format(m,'.6f'),'target',2*c)
dynamic()
tail()
irrational()
