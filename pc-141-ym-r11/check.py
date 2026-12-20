"""SU(2) Wilson: exact inequalities, no claim about the finite eigenvalue gap."""
from fractions import Fraction as Q
from math import factorial
from collections import defaultdict

def series(x,n):
    return sum((Q(x**j,factorial(j)) for j in range(n+1)),Q())

def tail(x,n):
    # e^(-x) * sum_{j>n} x^j/j! <= geometric tail / partial sum
    assert n+2>x
    return Q(x**(n+1),factorial(n+1))*Q(n+2,n+2-x)/series(x,n)

def check_degree(n):
    # SU(2) characters indexed by twice the spin. chi_1 chi_j=chi_{j+1}+chi_{j-1}.
    # Construct the coefficients of the shifted kernel versus its unshifted series.
    u={0:Q(1)}
    c=defaultdict(Q)
    d=defaultdict(Q)
    v=u
    for k in range(n+1):
        for j,a in u.items():c[j]+=a/factorial(k)
        for j,a in v.items():d[j]+=a/factorial(k)*series(20,n-k)
        def step(z,shift):
            w=defaultdict(Q)
            for j,a in z.items():
                w[j]+=shift*a
                w[j+1]+=10*a
                if j>0:w[j-1]+=10*a
            return {j:a for j,a in w.items() if a}
        u=step(u,20)
        v=step(v,0)
    assert c==d and all(x>0 for x in c.values()) and set(c)==set(range(n+1))
    assert sum(x*(j+1) for j,x in c.items())==series(40,n)
    assert sum((-1)**j*x*(j+1) for j,x in c.items())==1

for n in [0,1,2,4,8,16,32,64,96]:check_degree(n)
print('SU(2) coefficients exact, support, identity and negative identity tests passed')
print('side links n rational_upper_as_decimal n_minus_one_bound')
for side in [2,4,8,16,32,64,128,256,512,1024,10**6]:
    links=3*side**3
    n=40
    while 2*links*tail(40,n)>Q(1,1000):
        n+=1
    budget=2*links*tail(40,n)
    prev=2*links*tail(40,n-1)
    assert budget<=Q(1,1000)<prev
    print(side,links,n,'%.10g'%float(budget),'%.10g'%float(prev))
# Negative control: an unshifted scalar Taylor truncation at trace=-2 may be negative.
assert series(-20,19)<0
# A fixed degree loses a fixed fraction per edge even when the ground scale is removed.
n=40
r=series(20,n)/series(20,n+1)
assert 0<r<1 and r**5000<Q(99,100)
print('fixed n=40 fails 1 percent vacuum accuracy at 5000 or more links for this approximation')
print('No matrix gap certified')

