"""Exact side conditions and finite color checks for the run argument."""
from fractions import Fraction as Q
from itertools import product, combinations
assert __debug__
b=Q(19,10)
s=Q(99,50)
d=Q(3,5)
assert b**4*(2-b)>1 and Q(3,8)>d*d
assert 2-d*d==Q(41,25) and d*d/2<Q(3,16)
assert (2-d*d)/2>Q(1,2) and 2/b<Q(3,2)
assert Q(10,9)>4/b**2
w2=Q(10,9)**2*(1+Q(16,25)/b)
assert w2<2
print('Four-gap upper bound on forbidden distance squared', w2)
# Derivative of 4/s^2 - 3 sqrt(2-s) is positive on [1.9,1.98].
assert (8/b**3)**2*(2-b)<Q(9,4)
assert (4/s**2-d)**2<9*(2-s) and 2/b**2<d
c=Q('0.2551')
assert s**(-2)<c
assert 4*c-d<Q('0.421') and 3*c<Q('0.766') and 3*c-d<Q('0.166')
assert Q(4,9)/s<Q('0.48')**2 and 8*Q('0.48')**2<Q('1.36')**2
assert 64/s**5<Q(9,4)
assert Q(9,4)/9+Q('1.36')==Q('1.61')
assert 2-Q('0.421')>Q('3.22')*Q('0.421')
assert Q('0.48')*Q('0.166')**2<Q('0.014')
assert 2-Q('0.766')**2>(Q('1.17')+Q('0.014'))**2
assert 2+Q('0.4')**2-2*Q('0.4')<Q('1.17')**2
assert 2*s>(4*Q('0.4'))**2
assert 4*s**2>8 and 2*s**2>2*max(b,1+Q(5,8))**2
assert 2*d-3*c>c
assert (4*d*d/3)**2<s*Q('0.343')**2
assert 7*c-d<Q('1.186')
assert Q('0.4')+Q('0.343')+Q('0.014')==Q('0.757')
end=Q('0.757')**2+Q('1.186')**2
assert end<2
print('Upper bound at the three-layer interface',end)
# H/D4 is the Klein group. Use XOR coordinates.
for word in product(range(1,4),repeat=4):
    a=[0]
    for letter in word:a.append(a[-1]^letter)
    assert len(set(a))<5
for colors in combinations(range(4),3):
    missing,=set(range(4))-set(colors)
    assert all(missing^step in colors for step in range(1,4))
print('81 four-step words, 12 missing-color transitions')
# Test the two-block map on representatives of the D4 cross cells.
def transform(x):
    a,b,c,d=x
    return (a+b,a-b,c+d,c-d) # twice the image
def color(t):
    assert len({j%2 for j in t})==1
    return (t[0]%2,sum(t)%4)
for center in [(2,0,0,0),(1,1,1,1),(3,1,1,1)]:
    verts=[x for x in product(range(-2,4),repeat=4)
           if sum(x)%2==0 and sum((2*y-z)**2 for y,z in zip(x,center))==4]
    assert len(verts)==8
    for x,y in combinations(verts,2):
        assert (color(transform(x))==color(transform(y)))==all(x[i]+y[i]==center[i] for i in range(4))
print('Opposite pairs in three cross-cell representatives')
