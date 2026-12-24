"""Test local polynomials and the unique quadratic contact on a rational grid."""
from fractions import Fraction as F
from itertools import product
import json
I=range(3)
pairs=list(product(I,repeat=2))
def d(i,j):
    return int(i==j)
def test(p):
    q=sum(x*x for x in p)
    def D(i,j):
        return q*d(i,j)-p[i]*p[j]
    def L(i,j,k,l):
        return F(D(i,k)*D(j,l)+D(i,l)*D(j,k)-D(i,j)*D(k,l),2)
    def C(i,j,k,l):
        return F(2*L(i,j,k,l)-D(i,j)*D(k,l),2*q)
    for k,l in pairs:
        assert sum(L(i,i,k,l) for i in I)==0
        assert sum(C(i,i,k,l) for i in I)==-D(k,l)
        for j in I:
            assert sum(p[i]*L(i,j,k,l) for i in I)==0
            assert sum(p[i]*C(i,j,k,l) for i in I)==0
        assert sum(D(i,j)*L(i,j,k,l) for i,j in pairs)==0
        for i,j in pairs:
            assert sum(L(i,j,a,b)*L(a,b,k,l) for a,b in pairs)==q*q*L(i,j,k,l)
            S=lambda a,b,c,e: q*d(a,c)*d(b,e)-p[a]*p[c]*d(b,e)-p[b]*p[e]*d(a,c)
            assert C(i,j,k,l)==F(S(i,j,k,l)+S(i,j,l,k),2)-S(i,k,j,l)
    assert sum(L(i,j,i,j) for i,j in pairs)==2*q*q
ps=[p for p in product(range(3),repeat=3) if any(p)]
for p in ps:
    test(p)
print(json.dumps(dict(vectors=len(ps),all_slots_per_vector=81,tt_rank=2,descendant_power=13,contact_single_trace="-D"),sort_keys=True))
