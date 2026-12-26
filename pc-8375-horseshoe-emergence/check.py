"""Finite consistency and fault tests. No simulation of the infinite process."""
from fractions import Fraction as F
from itertools import product
from math import comb

def code(k,j):
    digits = bin((2*k-1)<<j)[2:]
    return '0'*(len(digits)-1)+digits
def prob(k,j):
    return F(1,2**len(code(k,j)))
def err(k,j):
    return F(1,2**(k+5+4*j))
codes = sorted(code(k,j) for k in range(1,129) for j in range(10))
assert len(set(codes)) == len(codes)
assert not any(b.startswith(a) for a,b in zip(codes,codes[1:]))
assert sum(F(1,2**len(w)) for w in codes)<1
for k in range(1,129):
    L = len(code(k,0))
    assert prob(k,0)>=F(1,8*k**2)
    lip = 6*(L+1)*(L+2)*8**L
    assert lip <= 100000*k**8
    assert lip*F(1,10**8*k**12)<prob(k,0)**2/4
    for j in range(10):
        p = prob(k,j+1)
        N = 256/(p**4*err(k,j))
        assert N.denominator==1
        noise = 16/(N*p**2)+16/(N*p**4)
        assert noise+4*err(k,j+1)<=err(k,j)
        # Substituting only quadratic slot growth destroys this estimate.
        assert noise/p**2+4*err(k,j+1)>err(k,j)
print("Prefix codes, error recursions and short-window controls",len(codes))
print("Euclidean recovery estimates",128)

def tail(n,r):
    return sum(comb(n,i)*r**i*(1-r)**(n-i) for i in range(n//2+1))
# All predictors can fail together. Independent-branch estimates would miss this.
p = F(1,4)
bad = F(1,128)
hit = (1+p)/2
overlap = (1-bad)*tail(255,hit)+bad*tail(255,1-hit)
naive = tail(255,(1-bad)*hit+bad*(1-hit))
assert overlap > bad and naive < bad/10
assert overlap <= bad + F(1,255*p*p)
print("Shared predictor fault: independent-tail shortcut rejected")
tau = F(1,32)
count = 0
for n in range(100):
    scale = F(n+1,n+3)
    delta = F(1,(n+1)*(n+2))
    for l,r,q in product([F(1,8),F(3,8)],repeat=3):
        R = scale*q
        P = (R-tau*(l+r)/2)/(1-tau)
        assert F(1,50) < P < F(1,2)
        mean = (1-tau)*P+tau*(l+r)/2
        assert mean*delta==q*F(1,(n+2)*(n+3))
        assert q*delta != mean*delta
        count += 1
print("Gap interpolation vertices and missing-ratio controls",count)
