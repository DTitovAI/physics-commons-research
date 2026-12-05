"""Exhaustive K6 blocker certificate, sharp witness, and direct Statevector checks."""
from collections import Counter
from itertools import combinations, product
from math import sqrt
import json
import numpy as np

V = range(6)
EDGES = list(combinations(V,2))


def mask(edges):
    return sum(1 << EDGES.index(tuple(sorted(e))) for e in edges)


def certify_blockers():
    lines = [mask(es) for es in combinations(EDGES,3)
             if len({v for e in es for v in e}) == 6]
    def hits(m):
        return all(m & line for line in lines)
    actual = {m for m in range(1 << 15) if hits(m) and
              all(not hits(m ^ (1 << i)) for i in range(15) if (m >> i)&1)}
    expected = set()
    for v in V:
        expected.add(mask((v,w) for w in V if w != v))
    for three in combinations(V,3):
        expected.add(mask((v,w) for v in three for w in V if w not in three))
    for four in combinations(V,4):
        expected.add(mask(combinations(four,2)))
    for c in V:
        for a,b in combinations([x for x in V if x != c],2):
            d = [x for x in V if x not in (a,b,c)]
            expected.add(mask([(a,b),*((i,j) for i in (a,b) for j in d)]))
    assert len(lines) == 15 and actual == expected
    return dict(sorted(Counter(m.bit_count() for m in actual).items()))


PAULIS = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
WORDS = list(product(range(4),repeat=2))
OBS = [np.kron(PAULIS[i],PAULIS[j]) for i,j in WORDS]


def commuting_triples():
    ans = []
    for a,b in combinations(range(1,16),2):
        ab = OBS[a] @ OBS[b]
        for c in range(b+1,16):
            if np.array_equal(ab,OBS[c]) or np.array_equal(ab,-OBS[c]):
                ans.append((a,b,c))
    assert len(ans) == 15
    return ans


def score(psi,triples):
    expect = [abs(np.vdot(psi,p @ psi)) for p in OBS]
    return max(min(expect[i] for i in t) for t in triples)


def action(z, word):
    # Apply individual Hermitian Paulis without a full tensor-product matrix.
    y = z.reshape((2,)*len(word))
    for k,p in enumerate(word):
        if p:
            y = np.moveaxis(np.tensordot(PAULIS[p],y,axes=([1],[k])),0,k)
    return y.reshape(-1)


def check_normal_forms():
    triples = commuting_triples()
    bloch = sum(PAULIS[i] for i in (1,2,3))/sqrt(3)
    magic = np.linalg.eigh(bloch)[1][:,-1]
    assert abs(score(np.kron(magic,magic),triples)-1/3) < 1e-12
    rng = np.random.default_rng(860)
    for _ in range(100):
        psi = rng.normal(size=4)+1j*rng.normal(size=4)
        assert score(psi/np.linalg.norm(psi),triples) >= 1/3-1e-12
    checked = 0
    for m in range(6):
        zero = np.zeros(2**m)
        zero[0] = 1
        plus = np.ones(2**m)/sqrt(2**m)
        for marked in (0,1):
            left = np.kron([1,0],zero) if marked else zero
            right = np.kron([0,1],plus) if marked else plus
            for theta in (0,np.pi/4,np.pi/2,np.pi,2.7):
                for radius in (0.45,0.999,1):
                    b = radius*np.exp(1j*theta)
                    psi = left+b*right
                    norm = np.linalg.norm(psi)
                    if norm < 1e-10:
                        continue
                    psi = psi/norm
                    if not marked and m <= 2:
                        embedded = np.zeros(4,dtype=complex)
                        embedded[:len(psi)] = psi
                        assert score(embedded,triples) >= 1/3-1e-12
                    else:
                        def floor_for(words):
                            return min(abs(np.vdot(psi,action(psi,w))) for w in words)
                        zs = list(product((0,3),repeat=m))
                        if marked:
                            def subgroup(p):
                                return [(f,)+z for f in (0,p) for z in zs]
                            best = max(floor_for(subgroup(p)) for p in (1,2,3))
                            assert best+1e-12 >= 1/sqrt(2**(m+1)+1)
                        else:
                            overlap = 2**(-m/2)
                            assert floor_for(zs)+1e-12 >= (1-2*overlap)/(2-2*overlap)
                    checked += 1
    return checked


if __name__ == '__main__':
    print(json.dumps({'minimal_blockers_by_size':certify_blockers(),
                      'two_qubit_random_checks':100,'sharp_two_qubit_floor':'1/3',
                      'canonical_pair_checks':check_normal_forms()},indent=2))
