"""Integer/rational diagnostics only. Run with python3 -B check.py."""
from fractions import Fraction as F
from itertools import product, combinations
from math import sqrt

def f(n):
    return (3**n + 2 + (-1)**n)//4

def mul(a,b):
    i,j=abs(a),abs(b)
    s=(1 if a*b>0 else -1)
    if i==1 or j==1:
        return s*i*j
    if i==j:
        return -s
    return s*(9-i-j)*(1 if (i,j) in ((2,3),(3,4),(4,2)) else -1)

def coeff(J):
    a=1
    for j in J:
        a=mul(a,j)
    return (1 if a>0 else -1) if abs(a)==1+len(J)%2 else 0

def rows(n,slots,axes):
    out={}
    for J in product((2,3,4),repeat=n):
        v=coeff(J)
        if not v:
            continue
        t=tuple(z for i,z in enumerate(J) if i not in slots)
        for i,x in zip(slots,axes):
            v*=x[J[i]-2]
        out[t]=out.get(t,0)+v
    return out

def length(row):
    return sum(z*z for z in row.values())

X=[(1,0,0),(0,1,0),(0,0,1),(2,3,-6),(-3,6,2)]
for n in range(2,9):
    assert sum(coeff(J)**2 for J in product((2,3,4),repeat=n))==f(n)
    for i in range(n):
        G=[rows(n,[i],[x]) for x in X[:3]]
        assert sorted(map(length,G))==[f(n-1)-(n%2)]*2+[f(n-1)]
        for a,b in combinations(G,2):
            assert sum(z*b.get(t,0) for t,z in a.items())==0
    if n%2==0 and n>=4:
        for i,j in combinations(range(n),2):
            for x,y in ((X[0],X[0]),(X[1],X[2]),(X[3],X[4]),(X[3],X[3])):
                assert length(rows(n,[i,j],[x,y]))==(f(n-2)-1)*sum(z*z for z in x)*sum(z*z for z in y)+sum(u*v for u,v in zip(x,y))**2
print("Quaternion coefficients, one-site Gram data at orders 2..8, and selected contractions at every pair of even orders 4,6,8 agree.")
b=F(21)
c=F(1)
tail=F(0)
for n in range(2,201):
    if n<=3:
        assert (f(n)-1)**2 >= 2*c*(c+1)
        c*=3
    elif n<=8:
        assert (f(n)-1)**2>=4*c*(c+1)
        c=(3*n*c+f(n))/(n+1)
        assert c==[F(129,5),F(224,3),F(1527,7),F(641),F(5675,3)][n-4]
    else:
        assert f(n)-1-2*c>0 and 3*(f(n)-1-2*c)**2>(c+1)**2
        c=(3*n*c+2*f(n))/(n+2)
    if n<5:
        continue
    assert f(n)-1-2*b>0 and 3*(f(n)-1-2*b)**2>(b+1)**2
    assert f(n)>2**n-1
    b=(3*n*b+2*f(n))/(n+2)
    assert f(n)<=b<21*3**(n-4) and b<=c
    if n%2:
        tail+=F(2*n*(n+1),3**n)
    assert b==f(n)+tail*3**n/((n+1)*(n+2))
    if n==5:
        assert b==F(437,7)
    if n in (5,6,10,20,50,100,200):
        print("N=%d  f=%d  radius endpoint ratio minus one %.10f"%(n,f(n),sqrt(float(b/f(n)))-1))
assert F(3**9,4)/F(5675,3)>F(13,5)
print("Both scalar inductions and the closed form agree through 200. No certification of global optimality for finite N.")
# A rank-two matrix has norm squared exactly at the 2-site cut.
# At the next order, determinant zeros on two axes still permit 7.
G=[rows(3,[0],[x]) for x in X[:3]]
assert sorted(map(length,G))==[2,2,3]
assert f(5)==3*f(4)-2 and f(6)==3*f(5)
# Altering the order-five recurrence to omit the two-unit loss fails.
assert F(437,7)!=3*f(4)
# The qubit slice at three sites is on the positivity-radius borderline.
assert f(3)==2**3-1 and 2<2**2
print("Threshold and parity controls agree. Three sites require the physical-boundary argument.")
