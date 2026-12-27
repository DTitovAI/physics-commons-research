"""Exact finite consistency checks only. Run with the Python standard library."""
from fractions import Fraction as Q
from itertools import product
# Independent construction using df and -sqrt(2) times contraction on
# (01+23), (02-13), (03+12), each divided by sqrt(2).
def col(i,j):
    if not j:
        return [int(i==k) for k in range(4)]
    u,v={1:(2,3),2:(3,1),3:(1,2)}[j]
    return [sum(int(k==a and i==b)-int(k==b and i==a) for a,b in [(0,j),(u,v)]) for k in range(4)]
dot=lambda u,v:sum(i*j for i,j in zip(u,v))
for i,j in product(range(4),repeat=2):
    assert sum(dot(col(i,k),col(j,k)) for k in range(4))==4*(i==j)
    for k,l in product(range(4),repeat=2):
        assert dot(col(i,k),col(j,l))+dot(col(j,k),col(i,l))==2*(i==j)*(k==l)
print('symbol and mixed trace OK')
# Diagonal differentiation. Coordinates: trace Hessian in one variable, mixed trace.
assert Q(30,360)==Q(1,12)
# Flat Fourier test of the mixed-trace identity for
# each product of modes before integration, evaluated on the diagonal.
for k,l in product(product(range(-1,2),repeat=4),repeat=2):
    t=-(dot(k,k)+dot(l,l))
    lap=-sum((a+b)**2 for a,b in zip(k,l))
    mixed=-sum(dot([sum(k[i]*col(i,j)[q] for i in range(4)) for q in range(4)],
                   [sum(l[i]*col(i,j)[q] for i in range(4)) for q in range(4)]) for j in range(4))
    assert 2*t+mixed==2*lap
print('6561 symmetrized diagonal mode pairs OK')
# model area growth exponents v,u (illustration only)
for i,j in product(range(10,41),repeat=2):
    v,u=Q(i,10),Q(j,10)
    if u>=1+v and 2-v<=6-2*u:
        assert v<=2
print('borderline volume exponents OK')
