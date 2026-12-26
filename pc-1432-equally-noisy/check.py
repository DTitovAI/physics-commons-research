"""Exact rational and permutation tests, with a rigorous three-site time enclosure."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product

def majority_transition(v,n):
    assert n%2
    m=int(bin(v).count('1')>n//2)
    return v if (v>>(n-1))==m else v^((1<<n)-1)

for n in (1,3,5,7,9,11,13):
    P=[majority_transition(v,n) for v in range(1<<n)]
    for v,u in enumerate(P):
        assert P[u]==v and (u>>(n-1))==(bin(v).count('1')>n//2)
    p=Q(1,10)
    b=sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range(n//2+1,n+1))
    assert b*b<=(4*p*(1-p))**n
print('Majority permutations and tail bounds checked through 13 bits')
def swap(v):
    return v^12 if bool(v&8)!=bool(v&4) else v
def lift(v):
    return (v&8)+majority_transition(v&7,3)
def final(v):
    return lift(swap(lift(v)))
for v in range(16):
    assert final(final(v))==v
    assert final(v)//8==int(bin(v&7).count('1')>=2)
print('All 16 basis inputs to the last four-site gate checked')
# Gamma=1. Upper bound on pi is 22/7. Check an example without exponentials.
G,p,n=10000,Q(1,10),13
pi_hi=Q(22,7)
assert G>2*pi_hi
tail=Q(3,5)**n
bound=3*(tail+3*pi_hi*n/(2*G))**2+2*pi_hi/G
lower=9*p/(128*(1+G))
assert 0<lower<bound<Q(1,1000)
print('At K=39, G=10000, theta=1, p=1/10: error below 1/1000')
# Full three-bit Gibbs populations plus real 011,100 coherence. Gamma=1.
def generator(p,G):
    L=[[Q(0) for _ in range(9)] for _ in range(9)]
    for v in range(8):
        for bit in (1,2,4):
            rate=1-p if v&bit else p
            L[v^bit][v]+=rate
            L[v][v]-=rate
    L[3][8]=2*G
    L[4][8]=-2*G
    L[8][4]=G
    L[8][3]=-G
    L[8][8]=-Q(3,2)
    return L
def pulse(p,G,s):
    a=p*(1-p)*(1-2*p)
    assert G*s<=a/4 and s<=1
    L=generator(p,G)
    def power(i):
        j=bin(i).count('1')
        return p**j*(1-p)**(3-j)
    term=[power(i) for i in range(8)]+[Q(0)]
    assert sum(term)==1 and term[4]-term[3]==a
    def dot(v,w):return sum(x*y for x,y in zip(v,w))
    assert all(dot(row,term)==0 for row in generator(p,0))
    u=s*max(sum(map(abs,col)) for col in zip(*L))
    assert u<=1
    acc=term[:]
    for j in range(1,25):
        term=[s*dot(row,term)/j for row in L]
        acc=[x+y for x,y in zip(acc,term)]
    # e^u <= e < 3 and the initial vector has l1 norm 1.
    radius=3*u**25/factorial(25)
    gain=p-sum(acc[4:8])
    # e^(-3/2) < 1/4 by the first four terms of exp(3/2).
    assert gain-radius>=a*(G*s)**2/8
    assert gain+radius<=(G*s)**2
    assert radius<Q(1,10**22)
    return gain-radius,gain+radius
for p,G in product([Q(1,8),Q(1,4),Q(2,5)],[Q(1,8),Q(1,2),Q(3)]):
    s=min(Q(1,16),p*(1-p)*(1-2*p)/(4*G))
    pulse(p,G,s)
a,b=pulse(Q(1,4),Q(1,4),Q(1,16))
assert Q(21,10**6)<a<=b<Q(23,10**6)
print('Nine thermal pulse checks plus one gain certified in (21,23) times 10^-6')
print('PASS')
