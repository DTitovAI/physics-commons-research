"""Off-diagonal row budgets at rare syndromes and Pauli sign conventions."""
from fractions import Fraction as Q
from itertools import product
from functools import reduce
from operator import xor
from math import log2

def decode():
    states=[[1,2j,-1-1j,3],[-1j,1+1j,1,2],[2,1j,3-1j,-2]]
    m=range(4)
    def moment(mat,u,v):
        return sum(mat[y][y^u]*(-1)**bin(y&v).count('1') for y in m)*1j**bin(u&v).count('1')
    def project(c):
        return [[i*complex(j).conjugate() for j in c] for i in c]
    def mul(a):
        return reduce(lambda b,c:b*c,a,1)
    matrices=[project(a) for a in states]
    r=[[0j]*4 for _ in m]
    for ys in product(m,repeat=3):
        u=reduce(xor,ys)
        for diff in m:
            r[u][u^diff]+=mul(A[i][i^diff] for A,i in zip(matrices,ys))
    mismatch = 0
    for u,v in product(m,repeat=2):
        uncorrected=mul(moment(A,u,v) for A in matrices)
        assert moment(r,u,v)==(-1)**bin(u&v).count('1')*uncorrected
        mismatch+=moment(r,u,v)!=uncorrected
    assert mismatch>0
    print("complex 2-qubit triple, wrong signs if phase omitted",mismatch)

def rare():
    # Each row of amplitudes is unnormalized. Ratios cancel the common norm.
    # All components are rational, even for probabilities below 10^-100.
    ys=range(4)
    powers=[0,16,55,82]
    L=11
    c=[[Q(1,10**(p+(i%3 if p else 0))) for p in powers] for i in range(L)]
    def value(diff):
        a=[Q(1),Q(0),Q(0),Q(0)]
        for z in c:
            a=[sum(a[k^j]*z[j]*z[j^diff] for j in ys) for k in ys]
        return a
    p=value(0)
    assert min(p)/sum(p)<Q(1,10**100)
    # beta=1/100 supplies an intentionally loose bound. Use the actual
    # square-root scale below to keep this small example informative.
    beta=Q(1,10**30)
    assert all(sum(y*y for y in z[1:])<=beta for z in c)
    h=2
    bound=(L+1)**(2*h+2)*(2*Q(1,10**15)+beta)**(L-2*h-1)/(1-beta)**L
    assert bound < Q(1,10**75)
    for x in (1,2,3):
        b=value(x)
        assert all(b[i] <= p[i]*bound for i in ys)
    print("12 row-relative inequalities, rarest probability below 10^-100")

def thresholds():
    for r in range(2,1001):
        L=16384*r**4
        assert (2*r+2)*log2(L+1) <= L/(64*r)
        assert L//(1024*r**3)>=2*r+3 and L//(64*r)>=2*r+3
        assert -L+4*r+2+L//(64*r)<=-2*r-2
    print("endpoint slack tested for n=1..999")

if __name__=="__main__":
    decode()
    rare()
    thresholds()
