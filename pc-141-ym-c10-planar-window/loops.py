"""Check face-pair counts and the differentiated word lengths on Z^4."""
from itertools import combinations
from collections import Counter
from math import comb

def move(x, i):
    y = list(x)
    y[abs(i)-1] += 1 if i > 0 else -1
    return tuple(y)

def back(path):
    return [-i for i in path[::-1]]

def face_counts(path):
    start = x = (0,)*4
    edges = []
    for i in path:
        y = move(x, i)
        edges.append(tuple(sorted([x,y])))
        x = y
    assert x == start and len(set(edges)) == len(edges)
    counts = Counter()
    for b,y in edges:
        i, = [a for a in range(1,5) if move(b,a)==y]
        for j in range(1,5):
            if j == i:
                continue
            for anchor in (b, move(b,-j)):
                counts[anchor,tuple(sorted((i,j)))] += 1
    return sum(comb(c,2) for c in counts.values())

def cut(path, other):
    assert len(path) == len(other)
    return path+[4]+back(other)+[-4]

def run_counts(k):
    ans = Counter()
    for sub in combinations(range(4),k):
        ends = (-1,)+sub+(4,)
        lengths = sorted(j-i-1 for i,j in zip(ends,ends[1:]) if j-i>1)
        ans[tuple(lengths)] += 1
    return dict(ans)


if __name__ == '__main__':
    p = [2,1,-2]
    faces = [face_counts(cut(p,[d,1,-d])) for d in (2,-2,3,-3)]
    assert faces == [14,11,11,11]
    assert face_counts(cut([2,1],[2,1])) == 8
    expected = [{(3,):2,(1,2):2},{(2,):3,(1,1):3},{(1,):4},{():1}]
    for k in range(1,5):
        assert run_counts(k)==expected[k-1]
    import json
    print(json.dumps(dict(three=faces,two=8,runs=[str(run_counts(k)) for k in range(1,5)])))
