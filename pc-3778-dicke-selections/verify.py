"""Exact covariance calculation from one or two windows. Python 3 and SymPy."""

from collections import Counter, defaultdict
from itertools import product
from math import prod
import json
import sympy as s


def falling(n, k):
    return prod(range(n-k+1, n+1)) if 0 <= k <= n else 0


def prescribed_probability(m, labels):
    counts = Counter(labels)
    return s.Rational(prod(falling(m[a], x) for a, x in counts.items()),
                      falling(sum(m), sum(counts.values())))


def window_moments(m, r):
    n, d = sum(m), len(m)
    if not 1 <= r <= n:
        raise ValueError("range must be between one and the ring size")
    patterns = list(product(range(d), repeat=r))
    mean = s.Matrix([n*prescribed_probability(m, p) for p in patterns])
    def entry(i, j):
        p, q = patterns[i], patterns[j]
        total = 0
        for offset in range(n):
            labels = dict(enumerate(p))
            for h, a in enumerate(q):
                site = (offset+h) % n
                if site in labels and labels[site] != a:
                    break
                labels[site] = a
            else:
                total += prescribed_probability(m, labels.values())
        return n*total
    second = s.Matrix(len(patterns),len(patterns),entry)
    return mean, second-mean*mean.T


def enumerate_moments(n,d,r):
    patterns = list(product(range(d), repeat=r))
    sectors = defaultdict(list)
    for word in product(range(d), repeat=n):
        composition = tuple(word.count(a) for a in range(d))
        hist = Counter(tuple(word[(j+k)%n] for k in range(r)) for j in range(n))
        sectors[composition].append([hist[u] for u in patterns])
    for m, rows in sectors.items():
        x = s.Matrix(rows)
        mean = x.T*s.ones(len(rows),1)/len(rows)
        yield m, mean, x.T*x/len(rows)-mean*mean.T


def energy_space(selection, r, d=None):
    """Basis images and word potentials. Supply the alphabet size for an empty selection."""
    if r < 1:
        raise ValueError("the interaction range must be positive")
    if not selection:
        if d is None or d < 1:
            raise ValueError("an empty selection needs an explicit alphabet size")
        return s.zeros(0, d**r), s.eye(d**r)
    n, actual_d = sum(selection[0]), len(selection[0])
    if d not in (None, actual_d) or any(
        len(m) != actual_d or sum(m) != n or min(m) < 0 for m in selection
    ):
        raise ValueError("occupation vectors must share a size and alphabet")
    moments = [window_moments(m,r) for m in selection]
    mean = s.Matrix.vstack(*(mu.T for mu, _ in moments))
    cov = sum((c for _,c in moments), s.zeros(mean.cols))
    potentials = s.Matrix.hstack(*cov.nullspace())
    return mean*potentials, potentials


def face_example(n=7):
    selection = [tuple(n*int(i==a) for i in range(3)) for a in range(3)]
    pairs = [(a,b) for a in range(3) for b in range(3) if a!=b]
    selection += [tuple((n-1)*int(i==a)+int(i==b) for i in range(3)) for a,b in pairs]
    energies, potentials = energy_space(selection,2)
    for a,b in pairs:
        assert energies[3+pairs.index((a,b)),:]-(s.Rational(n-2,n))*energies[a,:] == (
               energies[3+pairs.index((b,a)),:]-(s.Rational(n-2,n))*energies[b,:])
    assert energies.rank() == 6
    return {"sites":n,"selected_occupations":len(selection),"energy_dimension":6,
            "word_potential_dimension":potentials.cols}


def bernstein_checks():
    tests=0
    for n in range(2,26):
        for m in range(1,n):
            for k in range(1,n):
                feasible = range(max(0,k-n+m),min(k,m)+1)
                assert len(feasible)>=2
                assert any(n*a != k*m for a in feasible)
                tests += 1
    return tests


if __name__=="__main__":
    assert energy_space([], 2, d=2) == (s.zeros(0, 4), s.eye(4))
    cases=[]
    for n,d,r in [(5,2,2),(5,2,3),(4,3,2),(4,3,3)]:
        sectors=0
        for m,mean,cov in enumerate_moments(n,d,r):
            assert window_moments(m,r)==(mean,cov)
            sectors+=1
        cases.append({"sites":n,"labels":d,"range":r,"sectors":sectors})
    print(json.dumps({"exact_moments":cases,"cross_face":face_example(),
                      "obstructed_triples_N_m_k":bernstein_checks()},indent=2))
