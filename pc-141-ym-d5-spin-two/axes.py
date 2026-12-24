"""Exact checks of the angular rule, free constants and contaminant rejection."""
from fractions import Fraction as F
from itertools import product
import json
w = [F(1,6),F(5,9),F(5,18)]
s = [F(0),F(1,5),F(4,5)]
assert [sum(a*x**j for a,x in zip(w,s)) for j in range(3)] == [F(1),F(1,3),F(1,5)]
I = range(3)
n = [0,1,2]
def delta(i,j):
    return int(i==j)
def radial(i,j):
    return F(n[i]*n[j],5)
def kt(i,j):
    return 3*radial(i,j)-delta(i,j)
def check(c):
    tr = sum(c(i,i,j,j) for i,j in product(I,repeat=2))
    sq = sum(c(i,j,i,j) for i,j in product(I,repeat=2))
    diag = sum(w[i]*c(i,i,i,i) for i in I)
    q = sq - F(3,8)*tr
    assert 30*diag/4 - F(7,8)*tr == q
    return q,F(1,4)*tr
for a,b in product([delta,radial],repeat=2):
    check(lambda i,j,k,l: a(i,j)*b(k,l))
    check(lambda i,j,k,l: a(i,k)*b(j,l)+a(i,l)*b(j,k)+a(j,k)*b(i,l)+a(j,l)*b(i,k))
q,g = check(lambda i,j,k,l: 3*(kt(i,k)*kt(j,l)+kt(i,l)*kt(j,k)))
assert (q,g)==(F(9,2),9)
# S = transverse identity in the two spatial directions. B = tr(S) I - S.
assert check(lambda i,j,k,l:(delta(i,j)+radial(i,j))*(delta(k,l)+radial(k,l)))[0]==0
# Full fourth-moment quadrature. Use vv^t so no square roots are needed.
diags=[(1,x,y) for x,y in product((-1,1),repeat=2)]
for i,j,k,l in product(I,repeat=4):
    x=F(2,15)*int(i==j==k==l)+F(3,20*9)*sum(d[i]*d[j]*d[k]*d[l] for d in diags)
    assert x==F(delta(i,j)*delta(k,l)+delta(i,k)*delta(j,l)+delta(i,l)*delta(j,k),15)
assert F(2,15)+F(3,5*27)==F(7,45)!=F(1,7)
print(json.dumps(dict(fourth_entries=81,nodes=list(map(str,s)),weights=list(map(str,w)),c_times_pi2_b2=list(map(str,(q/16,g/16))),trace_leak=0),sort_keys=True))
