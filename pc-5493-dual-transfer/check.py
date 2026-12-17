"""Checks of stationary algebra, permutation signs, scaling and cancellation."""
from fractions import Fraction as F
from itertools import product,permutations
from math import hypot
from random import Random

def budgets():
    # Positive injection at one frequency. Match the two conserved moments
    # using dissipation at the endpoints. These are budgets only.
    print('endpoint ratio, W, resolvent deficit at 1')
    for m in [2,4,16,64,256,1024,4096]:
        a,b=F(1,m),F(m)
        D={a:(b-1)/(b-a),b:(1-a)/(b-a)}
        assert sum(D.values())==sum(x*w for x,w in D.items())==1
        h=lambda x:(x+x**2)/(1+x**2)
        W=sum(h(x)*w for x,w in D.items())
        for j in range(-12,13):
            K=F(2)**j
            deficit=sum(x/(1+K*x)*w for x,w in D.items())
            assert min(1,1/K)*W/4<=deficit<=2*max(1,1/K)*W
            if K==1:
                print(m,'%.9g'%W,'%.9g'%deficit)
    for x,c,g,K in product([F(2)**j for j in range(-5,6)],
                            [F(1,4),F(1),F(4)],[0,1,3],[F(1,4),F(1),F(9)]):
        den=1/x**2+c*x**(2*g)
        h=(x+c*x**(2*g+2))/(1+c*x**(2*g+2))
        assert h*den==c*x**(2*g)+1/x
        assert min(1,1/K)*h/10<=x/(1+K*x)<=5*max(1,1/K)*h

def wedge(p,q):
    return p[0]*q[1]-p[1]*q[0]

def check_triad(p,q,K):
    r=(-p[0]-q[0],-p[1]-q[1])
    if (0,0) in (p,q,r):
        return
    raw=sum(-wedge(i,j)/hypot(*i)/(K+hypot(*k)) for i,j,k in permutations([p,q,r]))
    a,b,c=[1/hypot(*k) for k in (p,q,r)]
    v=-wedge(p,q)*K*(a-b)*(b-c)*(c-a)/((1+K*a)*(1+K*b)*(1+K*c))
    assert abs(raw-v)<1e-10*(1+abs(v))
    if wedge(p,q)==0 or a==b or a==c or b==c:
        assert abs(v)<1e-12
    return v

def scales():
    worst=0
    for J,j in product(range(-22,23),repeat=2):
        K,H=2.**J,2.**j
        for l in range(-25,j+1):
            L=2.**l
            factor=L/H*(H/(H+K))**2*K/(K+L)
            norm=min(1,1/K)*((1+H)**2*(1+L))**(1/3)
            upper=2.**(-0.5*(abs(j-J)+j-l))
            ratio=factor/norm/upper
            worst=max(worst,ratio)
            assert ratio<=1.0000001
    print('largest sampled normalized ratio for equal high indices: %.9g'%worst)

budgets()
rng=Random(6189)
def point():
    return tuple(rng.randrange(-20,21) for _ in range(2))
for _ in range(12000):
    check_triad(point(),point(),2.**rng.randint(-18,18))
assert check_triad((1,0),(0,1),1)==0
assert check_triad((1,0),(3,0),1)==0
assert abs(check_triad((1,0),(0,2),1))>1.e-4
scales()
print('PASS: positive budgets, leakage identity, six orderings, scale decay.')
print('These tests do not generate stationary SQG solutions with vanishing leakage.')
