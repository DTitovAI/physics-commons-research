"""Exact scale constants and integer geometry for sections.md."""
from fractions import Fraction as Q
assert __debug__
assert (Q(1,1)/Q(7,8)**2-1)==Q(15,49)
assert Q(15,49)**6<Q(1,1024)
assert Q(3,2)/(1-Q(3,16))<2
assert 3+8*Q(1,8)**2<=Q(25,8)
assert Q(25,8)**3/512<Q(1,8) and Q(25,8)**3*2<64
assert 512*64**3==512**3
residues=set()
for h in [12,14,16,30,100]:
    for M in range(18*h,18*h*32):
        H=6*h
        j=0
        while 9*H<=M:
            H*=3
            j+=1
        residues.add(M%6)
        assert 3*H<=M<9*H and H<=M//3
        assert 54*h*3**j>M
        assert 2*(M//6)<=M//3 and M//3-2*(M//6) in [0,1]
assert len(residues)==6
print("PASS: exact constant inequalities, all residues and enlargement inequalities")

# Exact integer instance of the homogeneous bound. The term decreases on
# multiples of six beyond this point, by comparing successive ratios.
M=256
n=M//6
xi=Q(1,2)
bound=3*M**3*xi**n/(1-xi)
assert bound<Q(1,10000)
assert (Q(M+6,M)**3)*xi<1
print("M=256 beta=1/36, full-section TV upper bound",bound)
