"""Finite exact checks for the register classification and the unequal-ball supplement."""
from collections import deque
from itertools import combinations, permutations, product
import json
import numpy as np


def invariant_codes(m):
    """Enumerate all binary subspaces by adjoining one generator; test adjacent transpositions."""
    initial = frozenset({0})
    seen, stack = {initial}, [initial]
    while stack:
        c = stack.pop()
        for v in range(1, 1 << m):
            if v in c:
                continue
            child = c | frozenset(v ^ x for x in c)
            if child not in seen:
                seen.add(child)
                stack.append(child)
    def swap(x, j):
        return x ^ (3 << j) if ((x >> j) ^ (x >> (j+1))) & 1 else x
    kept = {c for c in seen if all(swap(x,j) in c for x in c for j in range(m-1))}
    full = frozenset(range(1 << m))
    rep = frozenset({0,(1 << m)-1})
    even = frozenset(x for x in full if x.bit_count() % 2 == 0)
    assert kept == {initial,rep,even,full}
    groups = len(kept)
    varying = sum(not c <= rep for c in kept)
    return {"all_codes":len(seen),"invariant":groups,
            "qubit_groups":[2*groups,groups+varying],
            "higher_groups":[2+groups,groups]}


def partitions(n):
    if n == 1:
        yield [0]
        return
    for v in partitions(n-1):
        for i in range(max(v)+2):
            yield [*v,i]


def invariant_partitions(n):
    def same_after(p, perm):
        return all((p[i] == p[j]) == (p[perm[i]] == p[perm[j]]) for i,j in combinations(range(n),2))
    swaps = []
    for i in range(n-1):
        s = list(range(n))
        s[i],s[i+1] = s[i+1],s[i]
        swaps.append(s)
    full_count = sum(all(same_after(p,s) for s in swaps) for p in partitions(n))
    assert full_count == 2
    return full_count


def simple_group_test():
    """Use A5 as a finite simple-group control of the two-label diagonal argument."""
    even = [p for p in permutations(range(5)) if sum(a>b for a,b in combinations(p,2)) % 2 == 0]
    idx = {p:i for i,p in enumerate(even)}
    mul = [[idx[tuple(a[b[k]] for k in range(5))] for b in even] for a in even]
    g,h = idx[(1,2,0,3,4)],idx[(1,2,3,4,0)]
    def generated(gens):
        start = (0,0)
        found, queue = {start}, deque([start])
        while queue:
            x,y = queue.popleft()
            for a,b in gens:
                z = (mul[x][a],mul[y][b])
                if z not in found:
                    found.add(z)
                    queue.append(z)
        return len(found)
    baseline = [(g,g),(h,h)]
    orders = [generated(baseline),generated(baseline+[(g,h)])]
    assert orders == [60,3600]
    return orders


def signed_extensions(m):
    """Recover the sign coset and test its cocycle on every subgroup of the signed permutations."""
    perms = list(permutations(range(m)))
    identity = perms[0]
    def act(p,x):
        return sum(((x >> j) & 1) << p[j] for j in range(m))
    def compose(p,q):
        return tuple(p[j] for j in q)
    elems = [(p,x) for p in perms for x in range(1 << m)]
    index = {v:i for i,v in enumerate(elems)}
    table = [[index[compose(p,q),x^act(p,y)] for q,y in elems] for p,x in elems]
    trivial = frozenset({0})
    groups,stack = {trivial},[trivial]
    while stack:
        h = stack.pop()
        unvisited = set(range(len(elems)))-h
        while unvisited:
            g = next(iter(unvisited))
            unvisited.difference_update(table[j][g] for j in h)
            gens = [*h,g]
            larger,queue = set(h),list(h)
            while queue:
                a=queue.pop()
                for b in gens:
                    c=table[a][b]
                    if c not in larger:
                        larger.add(c)
                        queue.append(c)
            larger=frozenset(larger)
            if larger not in groups:
                groups.add(larger)
                stack.append(larger)
    twisted = 0
    for group in groups:
        byperm = {}
        for i in group:
            p,x=elems[i]
            byperm.setdefault(p,set()).add(x)
        code = byperm[identity]
        twisted += int(any(0 not in vals for vals in byperm.values()))
        for p,vals in byperm.items():
            x=next(iter(vals))
            assert {act(p,c) for c in code}==code
            assert {x^c for c in code}==vals
            for q,other in byperm.items():
                y=next(iter(other))
                assert {x^act(p,y)^c for c in code}==byperm[compose(p,q)]
    assert twisted>0
    if m==2:
        swap=perms[1]
        g=index[swap,1]
        assert table[g][g]==index[identity,3]
        assert frozenset({0,g,table[g][g],table[table[g][g]][g]}) in groups
    return {"all_subgroups":len(groups),"some_permutation_without_pure_lift":twisted}


def cross_matrices(d):
    if d == 3:
        triples = [(0,1,2,1)]
    elif d == 7:
        triples = [(0,1,2,1),(0,3,4,1),(0,5,6,1),(1,3,5,1),
                   (1,4,6,-1),(2,3,6,-1),(2,4,5,-1)]
    elif d == 6:
        triples = [(i,2+j,4+k,(-1)**((i+j+k)//2))
                   for i,j,k in product(range(2),repeat=3) if (i+j+k)%2 == 0]
    else:
        raise ValueError(d)
    mats = np.zeros((d,d,d),dtype=int)
    for i,j,k,s in triples:
        for a,b,c in ((i,j,k),(j,k,i),(k,i,j)):
            mats[a,c,b] = s
            mats[a,b,c] = -s
    return mats


def extended_skew(s):
    return np.pad(s,((1,0),(1,0)))


def boost(v):
    ret = np.zeros((len(v)+1,len(v)+1),dtype=int)
    ret[0,1:] = ret[1:,0] = v
    return ret


def bracket(a,b):
    return a@b-b@a


def exceptional(p,q):
    l,k = cross_matrices(p),cross_matrices(q)
    a,b = np.eye(p,dtype=int),np.eye(q,dtype=int)
    for i in range(p):
        for j in range(p):
            expected = np.outer(a[i],a[j])+np.outer(a[j],a[i])-2*(i==j)*a
            assert np.array_equal(l[i]@l[j]+l[j]@l[i],expected)
    x = a[0]
    pperp = extended_skew(a-np.outer(x,x))
    xs = [np.kron(extended_skew(l[0]),boost(b[j]))+np.kron(boost(x),extended_skew(k[j])) for j in range(q)]
    obstructions = 0
    for i,j in combinations(range(q),2):
        comm = bracket(k[i],k[j])
        defect = comm + np.outer(b[i],b[j])-np.outer(b[j],b[i])
        expected = np.kron(np.eye(p+1,dtype=int),extended_skew(comm))-np.kron(pperp,extended_skew(defect))
        assert np.array_equal(bracket(xs[i],xs[j]),expected)
        obstructions += int(np.any(defect))
    assert (obstructions == 0) == (q == 3)
    return obstructions


if __name__ == "__main__":
    print(json.dumps({
        "arithmetic":"exact integer enumeration and matrix multiplication",
        "all_binary_subspaces":{m:invariant_codes(m) for m in range(2,6)},
        "invariant_partitions":{m:invariant_partitions(m) for m in range(2,7)},
        "A5_two_label_group_orders":simple_group_test(),
        "all_sign_permutation_extensions":{m:signed_extensions(m) for m in (2,3)},
        "basis_pairs_with_nonzero_bracket_defect_for_tested_cross_products":{
            f"{p}x{q}":exceptional(p,q) for p,q in ((3,3),(3,6),(3,7),(7,6))},
        "scope":"Finite tests. The register and unequal-dimension general arguments are written proofs."
    },indent=2))
