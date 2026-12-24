"""Exact finite tests of separately centered periods. Python standard library."""
from fractions import Fraction as F
from random import Random
import json

def reading(v, A, P, l, w):
    # Compute the connected reading from the raw trace and mean.
    Q = sum(x**P for x in v)
    trace = sum(x**(P-w)*A[i][i] for i,x in enumerate(v))
    gram = sum(x**(P-2*w-l)*y**l*A[j][i]**2
               for i,x in enumerate(v) for j,y in enumerate(v))
    return gram-trace*trace/Q, Q

def test(v,A,M,N,l,w):
    CN, qn = reading(v,A,N,l,w)
    CM, qm = reading(v,A,M,l,w)
    B = sum(v[j]**l*A[j][0]**2 for j in range(1,len(v)))
    rho = max(v[1:])**(M-N)
    theta = rho*qn/(1+rho*(qn-1))
    assert 0 <= rho <= theta < 1
    assert 0 <= CM-B <= theta*(CN-B)
    assert (CM-theta*CN)/(1-theta) <= B <= CM
    assert (CM/qm-theta*CN)/(1-theta) <= B
    return CM-B, CN-B, rho, theta

rng = Random(23003)
tested = 0
for w in range(4):
    for d in range(2,8):
        for z in range(1,20):
            v = [F(1), F(z,20)]+[F(rng.randrange(z+1),20) for _ in range(d-2)]
            A = [[F(rng.randint(-10,10),3) for _ in v] for _ in v]
            l = rng.randint(1,9)
            N = 2*w+l+rng.randint(1,10)
            M = N+rng.randint(1,10)
            test(v,A,M,N,l,w)
            tested += 1
            # Adding any multiple of the identity slab changes neither reading.
            D = [row[:] for row in A]
            for i in range(d):
                D[i][i] += 5*v[i]**w
            for P in (M,N):
                assert reading(v,A,P,l,w) == reading(v,D,P,l,w)
sharp = 0
for z in range(1,20):
    v = [F(1),F(z,20)]
    for w in range(5):
        a,b,rho,theta = test(v,[[F(0),F(0)],[F(2),F(1)]],20,15,3,w)
        assert a == theta*b and a > rho*b
        sharp += 1
rare = 0
for M in range(10,201,2):
    N = M*68//125
    t = F(1,2)
    v = [F(1),t]
    A = [[F(0),F(0)],[F(0),t**(-M//2)]]
    for P in (M,N):
        C,Q = reading(v,A,P,2,0)
        assert C/Q*t**(M-P) == 1/(1+t**P)**2
    rare += 1
print(json.dumps(dict(connected_checks=tested, centering_invariances=2*tested,
                      sharp_factor_and_failure_of_rho=sharp, critical_growth=rare),
                 sort_keys=True))
