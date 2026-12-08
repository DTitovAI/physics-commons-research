"""Independent finite check using all words instead of the moment formula."""
import json
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path

certificates = json.loads(Path(__file__).with_name("dual.json").read_text())
alphabet = range(4)
expected = {"pair1": (210, 336), "pair2": (150, 276),
            "rectangle_upper": (3, 16), "rectangle_lower": (-3, -16)}
assert set(certificates) == set(expected)
for name, (scale, wanted) in expected.items():
    spec = certificates[name]
    assert spec["scale"] == scale
    pair = name.startswith("pair")
    split = 8 - int(name[-1]) if pair else 2
    counts = Counter()
    corners = []
    for word in product(alphabet, repeat=8):
        shared = word[:split].count(0)
        tail = word[split:]
        if pair:
            key = (shared, tail.count(0), tail.count(1))
        else:
            left, right = tail[:3], tail[3:]
            key = (shared, left.count(0), left.count(1), right.count(0), right.count(1))
            if shared == 2 and left in ((0,0,0),(1,1,1)) and right in ((0,0,0),(1,1,1)):
                corners.append(key)
        counts[key] += 1
    assert sum(counts.values()) == 65536
    assert len(corners) == (0 if pair else 4)
    def value(key):
        s = 0
        for term, coefficient in spec["terms"].items():
            exponents = list(map(int,term))
            assert len(exponents) == len(key) and sum(exponents) <= 4
            s += coefficient * prod(comb(k,e) for k,e in zip(key,exponents))
        return s
    total = Fraction(sum(n*value(key) for key,n in counts.items()),128) - sum(map(value,corners))
    assert total == wanted
    tested = 0
    for key in counts:
        if pair:
            event = key[0] == split and (key[1] == 8-split or key[2] == 8-split)
        else:
            i,j,k,l,m = key
            if i+max(j,k) >= 4 or i+max(l,m) >= 4:
                continue
            event = i==j==k==1 and l==2
        assert value(key) >= (scale if event else 0)
        tested += 1
    print(name, "65536 words,", tested, "admissible profiles, signed sum", total, "ratio", total/scale)
print("Finite identities verified by enumeration. No AME existence decision.")
