"""Independent rational count of outliers, including a root at threshold."""
from math import comb
from fractions import Fraction as Q

def counts(m,M,s):
    # D_{3m} as a polynomial in u shifted about 1+1/M-s.
    a=1+Q(1,M)-s
    c=[Q(0)]*(m+1)
    for j in range(m+1):
        h=m-j
        w=(-1)**j*comb(3*m-2*j,j)*Q(27,4)**h
        for i in range(h+1):
            c[i]+=w*comb(h,i)*a**(h-i)
    signs=[z>0 for z in c if z]
    return (3*sum(a!=b for a,b in zip(signs,signs[1:])),3*int(not c[0]))

if __name__=='__main__':
    b=1+Q(1,8)-Q(4,27)
    assert [counts(1,8,b+t) for t in [-Q(1,10000),0,Q(1,10000)]]==[(0,0),(0,3),(3,0)]
    series=[counts(3,8,s)for s in [Q(11,20),Q(23,25),Q(1),Q(121,100),Q(99,50)]]
    assert series==[(3,0),(6,0),(6,0),(9,0),(9,0)]
    print('N=3, M=8 at s=%s: 0 detached and 3 critical'%b)
    print('N=9, M=8 (detached,critical)',series)
    for m in [1,2,5,11,30,70]:
        vals=[counts(m,3*m,Q(i,10))[0] for i in range(5,21)]
        assert vals==sorted(vals) and vals[-1]==3*m
        print('N=M=%d, s=0.5 through 2.0'% (3*m), vals)
