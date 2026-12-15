"""Independent enumeration and direct summation using the four matched sites."""
from itertools import product, permutations, combinations
from collections import Counter
from pathlib import Path
from math import comb
import json

def test(v):
    if not v:
        raise ArithmeticError("failed independent check")

perms = list(permutations(range(4)))
def canonical(M):
    # M is a multiset of matchings. Gauge any chosen column to the identity.
    res = []
    for s in (M,tuple(tuple(z.index(y) for y in range(4)) for z in M)):
        for col in set(s):
            for order in perms:
                key = [col[j] for j in order]
                res.append(tuple(sorted(tuple(key.index(z[j]) for j in order) for z in s)))
    return min(res)

def enumerate_types():
    # Three or more repetitions of a symbol at a right vertex are forbidden.
    # Generate by appending columns, quotient at *each* cardinality.
    front = {((0,1,2,3),)}
    for _ in range(4):
        more = set()
        for M in front:
            for col in perms:
                if all(sum(z[i]==col[i] for z in M) < 2 for i in range(4)):
                    more.add(canonical(M+(col,)))
        front = more
        print("partial size, orbit count:",len(next(iter(front))),len(front))
    return front

def check():
    data = json.loads(Path(__file__).with_name("separating.json").read_text())
    test(enumerate_types()=={canonical(tuple(perms[t] for t in g)) for g,_ in data})
    patterns = []
    for a in range(4):
        for J in combinations(range(5),4-a):
            for z in product(range(4),repeat=len(J)):
                patterns.append((a,dict(zip(J,reversed(z)))))
    for g,f in data:
        # Expand each indicator on its free suffix sites and actual triples.
        h = Counter()
        mean = 0
        for index,c in f.items():
            a,fixed = patterns[int(index)]
            for free in product(range(4),repeat=5-len(fixed)):
                it = iter(free)
                y = tuple(fixed[j] if j in fixed else next(it) for j in range(5))
                for matches in range(4):
                    h[matches,y] += c*comb(matches,a)
        for (k,y),v in h.items():
            mean += comb(3,k)*3**(3-k)*v
            if k<3: test(v>=0)
        left = sum(h[3,(j,)*5] for j in range(4))
        right = sum(h[3,row] for row in zip(*(perms[t] for t in g[::-1])))
        test(mean < 256*min(left,right))
    print("Independent orbit and uniform-cube tests passed for",len(data),"witnesses.")

if __name__=="__main__":
    check()
