"""Reproduce the exact two-sided barrier, basis and polynomial dimension formula."""
from collections import Counter
from itertools import product
import json
from memory import Basis, Code, bits

WALK = [0,6,5,13,4,11,18,19,25,31,30,37,29,43,42,35,28,21,15,14,9,3,7,2,1,0]


def certificate(code):
    assert code.L == 7
    labels, edges, _, closed = code.component(4)
    products = Basis()
    witnesses = []
    maximal = 0
    for species in (0,1):
        for z,y,x in product(range(7),repeat=3):
            route = []
            for p in WALK:
                u,v = p%7,p//7
                q = code.site(x+u,y+v,z) if species==0 else code.site(x+u,y+u,z+v)
                route.append(species*code.volume+q)
            syndrome,label,peak = code.path_summary(route)
            assert syndrome == 0 and label and peak == 5
            maximal = max(peak,maximal)
            if products.add(label):
                witnesses.append({"species":species,"shift":[x,y,z],"logical_label":label})
    assert closed and len(products.pivots)==12
    assert edges==96040 and len(labels)==36016
    return {"period":7,"physical_qubits":code.size,"rank_per_check_type":code.check_rank,
            "logical_qubits":len(code.x_logicals),"physical_X_logicals":[list(bits(v)) for v in code.x_logicals],
            "dual_physical_Z_logicals":[list(bits(v)) for v in code.z_logicals],
            "cap_four_component":dict(sorted(Counter(s.bit_count() for s in labels).items())),
            "cap_four_directed_edges":edges,"consistent_all_cycles":closed,
            "walk_in_planar_coordinates_u_plus_7v":WALK,"generating_X_walks":witnesses,
            "rank_of_generating_X_walks":len(products.pivots),"max_violations":maximal}


def poly_product(a,b):
    result = 0
    for i in bits(b):
        result ^= a << i
    return result


def power(a,n):
    value = 1
    while n:
        if n & 1:
            value = poly_product(value,a)
        a = poly_product(a,a)
        n //= 2
    return value


def gcd(a,b):
    while b:
        while a and a.bit_length()>=b.bit_length():
            a ^= b << (a.bit_length()-b.bit_length())
        a,b = b,a
    return a


def logical_count(L):
    d = gcd(gcd((1<<L)^1,power(3,L)^1),power(7,L)^1)
    return 2*(d.bit_length()-1)


if __name__ == "__main__":
    result = certificate(Code(7))
    for L in range(2,9):
        assert logical_count(L) == len(Code(L).x_logicals)
    for L in range(1,65):
        assert logical_count(2*L) == 2*logical_count(L)
    for m in range(2,10):
        q = 1 << m
        assert logical_count(q-1)==2*(q-2-2*int(m%2==0))
    result["logical_qubits_at_Mersenne_periods"] = {str((1<<m)-1):logical_count((1<<m)-1) for m in range(2,8)}
    print(json.dumps(result,sort_keys=True,indent=2))
