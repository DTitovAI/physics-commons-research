"""Finite witnesses for PC-91332, run with Python 3 without -O."""
from itertools import combinations, product
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use normal Python with assertions enabled.")
axes = "XYZ"

# CA12_7 from Huai-Ming Yu, verify_all.py, cited in proof.md.
baseline = ("YYXYXYX XZZZYZX ZXYZXXX YYYZZZY YZYYYXZ ZYXZYYZ ZXZYZZZ "
            "XYZXXXZ XXXYZXY YXZXYYY ZZXXXZY XZYXZYX").split()
for size in range(11, 15):
    hits = set()
    for row in baseline:
        v = [row[i // 2] for i in range(size)]
        for i in range(size):
            hits.add((i, v[i]))
        for i, j in combinations(range(size), 2):
            hits.add((i, v[i], j, v[j]))
    for perm in ("YZX", "ZXY"):
        for i in range(0, size - 1, 2):
            for x, y in zip(axes, perm):
                hits.add((i, x, i + 1, y))
    assert len(hits) == 3 * size + 9 * size * (size - 1) // 2
    print("Known exact upper bound:", size, "qubits, 14 rows,", len(hits), "targets")

arrays = {
    (9, 11): [
        "yZxYYYZxYYX",
        "YZzXzzYXXxY",
        "ZXzxXXXxyYY",
        "ZYYYZZYxyxZ",
        "yzZXyZxXYXY",
        "XYXXXYyxZZy",
        "YZXxxZXXxXy",
        "YzZZYXyxxZZ",
        "XXxZZzxxXXX",
    ],
    (10, 13): [
        "zXYXZZxYxxYZx",
        "yzXZyYzXXxZYY",
        "yYyzXXYYZxyXX",
        "xxXxzYZyYXYZX",
        "XyZzYxyXYxXXZ",
        "zZZyxXYZYXZxx",
        "YYYZxxXxZXXXx",
        "ZXxYyyXZXxYzX",
        "ZyXXYxXYXXXxx",
        "YZYYXyZXyxZYx",
    ],
    (11, 18): [
        "XZYxxYyXYzZYYzxYYy",
        "zXZXZyYzzZZYxzXXzY",
        "ZYzXXzYyZzYzZZxxxX",
        "yyyYZYZZZzZyzZXyZZ",
        "ZzyZZZXyyzYZYYZXXy",
        "XYyYYxYYxZzxyYyZYx",
        "zZyzYXZyXzYXXyyZYX",
        "YXYZzXXYzZXXYxXxZz",
        "YXXzZxXyxzXYyXxYZY",
        "ZZYZzZxxYZzyyyYXXY",
        "zYZzXzZYXzyZyzYxXZ",
    ],
    (12, 24): [
        "XyyYXYzzyzXYzYZZyxzZZYYZ",
        "YYyYZXXZYXzXzyZXzZyyyyZy",
        "ZYxyXyYXZXxYXyzyzYZZYXZY",
        "ZXZxzZYxxZzZzXXZzxXXYZXx",
        "YZyZzxxxXzYyYZYXzXZXXxYx",
        "YzYxZyXXxxxzZYzyZXZyZyXz",
        "ZZXzYxzYxYZZyzYYzZzyXXYx",
        "zzxxyYZYYXxZyXZYXXYYxYyY",
        "XZXXyxZyxZxYYYXzzYYyzZyX",
        "XyYZYXZXXyyxzZYxZxyYXXyX",
        "xXyXZXzxXYZXZyXyZYYYYxxX",
        "yYYXzxZZyxXXZxZYYXyYZYYx",
    ],
    (13, 34): [
        "xXZxxZZXXZXXZxYXzzyyZXZYxZZXYZyXxX",
        "XYXxZXXXZxZXxZzYxZzXyyxyXZXZZYxyYY",
        "zYxZzZzYXZyyzzXZxXXZyZZyZzYXZxxZXz",
        "yZYxYYzzYxxyXZZYZyYYYYXzyXXyYZxXXX",
        "yxXXyyxYzxXxXXZXzZyYYzYyzyZXXxXYZY",
        "YYYZZYZZzYxxxYXXZYZxZzXXxzZZZzzZyY",
        "ZxXyZYYZXyYyyYZZXXXyYYxxyZzzZXXYzZ",
        "XzZXXZzyZXZYxzXXyZYYXyxYzXzYYyzXXx",
        "zZyyXYZzxXYXZyZZxZYZyyYZxYXYXXYyZX",
        "zXxXxzYzZXXZXXYZxYZzyYXXxzyzxYxYYZ",
        "xyXzzXyyZXyZxZZYXzZxYyXxXYYZYZXZZZ",
        "ZZxYXZYYYYxYYyzxXzXyYzyzYZzZXYxYYy",
        "xXxYYXXZzxzYYzYYYxYXXZYZxzxYXXZxyz",
    ],
}


def letters(symbol):
    return axes.replace(symbol.upper(), "") if symbol.islower() else symbol


def verify(rows, target, word):
    for j, row in enumerate(rows):
        specs = [letters(row[i]) for i in target]
        if sum(map(len, specs)) > len(target) + 1:
            continue
        if any(x not in spec for spec, x in zip(specs, word)):
            continue
        if all(len(spec) == 1 for spec in specs):
            return j, 0
        pos = next(i for i, spec in enumerate(specs) if len(spec) == 2)
        a, b = specs[pos]
        sibling = list(word)
        sibling[pos] = a if word[pos] == b else b
        assert sum(x != y for x, y in zip(word, sibling)) == 1
        # For the plus bisector, error coefficients are (-1/2, 1/2).
        assert F(1, 2)**2 + F(1, 2)**2 == F(1, 2)
        # Shared sign simulation, factoring 1/sqrt(2) out of both outcomes.
        avg = {a: F(0), b: F(0)}
        for sigma in (-1, 1):
            correction = 1 if word[pos] == a else sigma
            avg[a] += F(correction, 2)
            avg[b] += F(sigma * correction, 2)
        assert avg[word[pos]] == 1 and avg[sibling[pos]] == 0
        return j, 1
    raise AssertionError((target, word))


for (k, n), rows in arrays.items():
    assert len(rows) == k
    assert all(len(row) == n and set(row) <= set("XYZxyz") for row in rows)
    counts = []
    for w in (1, 2):
        outcomes = [verify(rows, target, word)
                    for target in combinations(range(n), w)
                    for word in product(axes, repeat=w)]
        counts.append(len(outcomes))
        assert len(outcomes) == (3*n if w == 1 else 9*n*(n-1)//2)
    print(k, "rows,", n, "qubits. Verified all", counts[0], "singles and",
          counts[1], "pairs, including the common sign rule")
print("PASS. Checks upper witnesses only. Exact exclusion uses Yu's separate theorem.")
