"""Finite identities in the tidy construction. Standard library only."""
from fractions import Fraction as F
from math import log, sqrt

I = (1,0,0,1)
D = (2,0,0,F(1,2))
def mul(a,b):
    x,y,z,t = a
    u,v,w,q = b
    return x*u+y*w, x*v+y*q, z*u+t*w, z*v+t*q
def inv(a):
    x,y,z,t = a
    assert x*t-y*z == 1
    return t,-y,-z,x
def power(a,n):
    v = I
    for _ in range(n):
        v = mul(a,v)
    return v
def product(word):
    v = I
    for a in word:
        v = mul(a,v)
    return v
def copy_pair(w,e,y):
    m = len(w)//2-1
    a,b = w.copy(),w.copy()
    a[m] = mul(e,w[m])
    a[-1] = mul(y,w[-1])
    b[0] = mul(w[0],inv(y))
    b[m] = mul(inv(e),w[m])
    return a,b
def rot(a,b,c):
    return F(a,c),-F(b,c),F(b,c),F(a,c)
def conjugate(r,x):
    return mul(mul(r,x),inv(r))
def lognorm(a):
    inv(a)
    t = float(sum(x*x for x in a))
    return .5*log((t+sqrt(max(0.,t*t-4)))/2)
nchecks = 0
mutants = 0
for u in [I,rot(3,4,5),rot(5,-12,13)]:
    for v in [I,rot(8,15,17)]:
        for s in [1,2,8,128]:
            S = mul(mul(u,(s,0,0,F(1,s))),inv(v))
            w = [inv(D),mul(S,D),inv(S),I]
            assert product(w)==I
            for z in [0,F(1,32),F(1,2),F(-1,8)]:
                e,y = conjugate(u,(1,0,z,1)),conjugate(v,(1,z,0,1))
                a,b = copy_pair(w,e,y)
                B = product(a)
                assert B[0]+B[3]==2+z*z*s*s
                assert product(b)==inv(B) and b[-1]==I
                assert product(a*3+b*3)==I
                if z:
                    # Deliberately invert the factors without reversing their order.
                    wrong = copy_pair(w,inv(e),inv(y))[0]
                    assert mul(product(wrong),B)!=I
                    mutants += 1
                nchecks += 1
print("Exact path samples",nchecks,"wrong-order controls detected",mutants)
w = [D]*63+[I]+[inv(D)]*63+[I]
assert len(w)==128 and product(w)==I
a,b = copy_pair(w,(1,0,F(1,2),1),(1,F(1,2),0,1))
S2 = power(product(a),16)
assert mul(power(product(b),16),S2)==I
assert S2[0] >= 2**(16*(126-3))
assert 2*63-10==116
print("Actual first subdivision into 32 copies: return, last letter, growth passed")
tested = 0
for w in [w,a[:]+b[:]]:
    p = len(w)
    assert product(w)==I
    L = max(lognorm(t) for t in w)
    for n in range(1,p//4+1):
        covered = []
        for start in (0,p//2):
            for offset in range(n):
                covered += list(range(start+offset,start+p//2-n+1,n))
        assert len(set(covered))==p-2*(n-1)==len(covered)
        q = w+w
        block_sum = sum(lognorm(product(q[i:i+n])) for i in range(p))
        assert block_sum+4*n*n*L+1e-8 >= 2*n*lognorm(product(w[:p//2]))
        tested += 1
print("Offset and integral inequality tests",tested)
