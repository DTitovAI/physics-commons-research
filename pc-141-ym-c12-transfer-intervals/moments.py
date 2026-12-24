# Exact rational tests of the two finite-length constructions.
from fractions import Fraction as F
from math import prod
import json


def test(n):
    degree = 2*n+2
    nodes = [F(1,2**19),F(1,2**11)] + [F(2,32)+F(i,degree*32) for i in range(degree)]
    weights = [1/prod(x-y for y in nodes if x != y) for x in nodes]
    def side(sign):
        mass = sum(abs(w) for w in weights if sign*w > 0)
        return [(x,abs(w)/(2*mass)) for x,w in zip(nodes,weights) if sign*w > 0]+[(F(1,32),F(1,2))]
    left,right = side(-1),side(1)
    assert {min(x for x,w in a) for a in (left,right)} == set(nodes[0:2])
    def moment(a,k):
        return sum(w*(1-x)**k for x,w in a)
    assert all(moment(left,k)==moment(right,k) for k in range(degree+1))
    def ratio(a,k):
        sums = [sum(w*x**j*(1-x/2)**(2*k) for x,w in a) for j in (0,2)]
        return sums[1]/sums[0]
    data = [ratio(left,k) for k in range(n+1)]
    assert data == [ratio(right,k) for k in range(n+1)]
    assert all(v >= w for v,w in zip(data,data[1:]))
    assert moment(left,degree+1) != moment(right,degree+1)
    return [n,len(nodes),degree]


def bounds():
    count = 0
    for R in (4,8,16,32):
        a = [(F(1,R),F(1,4)), (F(1,2**16),F(1,4)), (F(1),F(1,2))]
        for n in (1,R,2*R,3*R):
            polys = [[0]*n+[1], [1]*(n+1), [k**2+1 for k in range(n+1)]]
            for coefs in polys:
                def mass(j):
                    return sum(w*x**j*(sum(z*(1-x)**k for k,z in enumerate(coefs))/sum(coefs))**2
                               for x,w in a)
                assert mass(2)/mass(0) >= F(1,4*R**2)*(1-F(1,R))**(2*n)
                count += 1
    return count


if __name__ == "__main__":
    print(json.dumps(dict(length_nodes_equal_degree=[test(n) for n in (0,1,2,4,8,12)],
                          positive_polynomial_checks=bounds()),sort_keys=True))
