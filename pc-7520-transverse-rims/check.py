"""Exact finite checks of the cancellation identities and exponent tests."""
from fractions import Fraction as F
from itertools import product

s = range(9)
t = [(x+3) % 9 for x in s]
m = [1, 2, -1]*3
u = [(x//3 - 1, (x//3)**2 - F(5, 3)) for x in s]
assert all(sum(m[x]*u[x][i] for x in s) == 0 for i in range(2))
assert all(m[x] == m[t[x]] for x in s)
def b(x,y):
    return 10**(1 + (x+y)**2) + x*y
def clip(z):
    return min(10**22, max(-10**22, z))
def k(x,y):
    return u[x][0]*(3*y-2) + (x*x+2)*u[y][1]
def mean(f):
    return sum(m[x]*m[y]*f(x,y) for x,y in product(s, repeat=2))
def split(x,y):
    return b(x,t[y])-b(t[x],t[y])+b(x,y)-b(x,t[y])
assert all(split(x,y)==b(x,y)-b(t[x],t[y]) for x,y in product(s, repeat=2))
assert mean(split)==mean(k)==0
assert mean(lambda x,y:clip(b(x,y))-clip(b(t[x],t[y])))==0
assert mean(lambda x,y:b(x,y)-b(t[x],t[y])+1)!=0
def coords(x):
    a, c = u[x]
    return -a, (5*a-3*c)/2
p = (0,3)
for x,y in product(s, repeat=2):
    v, w = coords(x), coords(y)
    assert k(x,y)==sum(v[i]*k(p[i],y)+k(x,p[i])*w[i] for i in range(2))-sum(
        v[i]*w[j]*k(p[i],p[j]) for i,j in product(range(2), repeat=2))
print("81 endpoint pairs: signed cancellation, clipping and basis expansion passed")
for a,c in product([F(j,100) for j in range(1,51)], [F(j,100) for j in range(1,101)]):
    assert (2+(2*a-1)/(a*c)>0)==(2*a*(1+c)>1)
assert 2*F(366,1000)*(1+F(366,1000)) < 1 < 2*F(367,1000)*(1+F(367,1000))
print("5000 exponent pairs: strict band-summability test passed")
