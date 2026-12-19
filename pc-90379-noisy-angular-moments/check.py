"""Exact rational certificate for the number in the theorem. Standard library."""
from fractions import Fraction as Q
from math import comb, factorial

def atan(x):
    a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(32))
    return a, a+x**65/65

a, b = atan(Q(1,5))
c, d = atan(Q(1,239))
pl, ph = 16*a-4*d, 16*b-4*c
t = Q(1,3)
al = sum(t**(2*j+1)/(2*j+1) for j in range(30))
ah = al + t**61/(61*(1-t*t))
def levels(s):
    B = sum(Q(comb(2*j,j)*comb(4*j,2*j),64**j*(2*j+1))*s**(2*j)
            for j in range(24))
    return s*pl*B/4, s*ph*(B+s**48/(1-s*s))/4

sl, sh = Q('0.43574412649'), Q('0.43574412652')
assert levels(sl)[1] < al < ah < levels(sh)[0]
def series(z,kind):
    k = 0 if kind=='cosh' else 1
    def term(m):
        return z**m/(factorial(m)*(m if kind=='H' else 1))
    assert 0 < z < 2
    lo = sum(term(2*j+k) for j in range(15))
    return lo, lo+2*term(30+k)
def coth(z):
    l,h = series(z,'cosh')
    a,b = series(z,'sinh')
    return l/b-1/z, h/a-1/z

zl,zh = Q('1.07456289995'),Q('1.07456289996')
assert coth(zl)[1] < Q(1,3) < coth(zh)[0]
Al,Ah = zl/(2*series(zh,'sinh')[1]),zh/(2*series(zl,'sinh')[0])
Hl,Hh = 4*Al*series(zl,'H')[0],4*Ah*series(zh,'H')[1]
k = Q(7,2)
ll,lh = Q('10.17919'),Q('10.17920')
assert 0 < Hl < Hh < k
assert series(ll*sh/k,'sinh')[1] < 2*pl*Al/(k-Hl)
assert 2*ph*Ah/(k-Hh) < series(lh*sl/k,'sinh')[0]
assert sh < 4*al/ph  # all-orders modulation uses a larger frequency
assert lh-ll <= Q(1,100)
print('0.43574412649 < s < 0.43574412652')
print('1.07456289995 < Z < 1.07456289996')
print('10.17919 < k lambda_star/s < 10.17920')
print('width = 1/100000, all endpoint tests use rational arithmetic')

# Exact finite identity testing the Laurent subtraction for |z|>1.
P = [Q(1), Q(-3), Q(2), Q(4), Q(7), Q(-1), Q(2)]
N = len(P)-1
v = [Q(-1), Q(-1,3), Q(1,3), Q(1)]
d = [Q(-1), Q(3), Q(-3), Q(1)]
moment = [sum(h*x**j for x,h in zip(v,d)) for j in range(N)]
assert moment[:3] == [0]*3 and moment[3]
def poly(x):
    return sum(c*x**j for j,c in enumerate(P))
for z in [Q(101,100),Q(-3,2),Q(2)]:
    S = sum(h/(z-x) for x,h in zip(v,d))
    left = poly(z)*(S-sum(h/z**(j+1) for j,h in enumerate(moment)))
    integral = sum(h*poly(x)/(z-x) for x,h in zip(v,d))
    negative = sum(P[i]*moment[j]*z**(i-1-j) for j in range(N) for i in range(j+1))
    assert left == integral-negative
    assert left != integral
print('exterior Laurent identity passed at 3 arguments, dropping the negative powers failed at all 3')
