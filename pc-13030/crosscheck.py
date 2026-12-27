"""Exhaust all subsets through a fixed leaf and test the tree block condition."""
from itertools import product


def permutations(d,h):
    words = list(product(range(d),repeat=h))
    ix = {w:i for i,w in enumerate(words)}
    for t in range(h):
        for prefix in product(range(d),repeat=t):
            for c in range(d-1):
                def flip(w):
                    if w[:t]!=prefix or w[t] not in (c,c+1):
                        return w
                    return prefix+(2*c+1-w[t],)+w[t+1:]
                yield [ix[flip(w)] for w in words]


def blocks(d,h):
    # A subset B is a block iff any two distinct translates are disjoint.
    n = d**h
    masks = []
    for gen in permutations(d,h):
        row = [0]*(1<<n)
        for i in range(1,1<<n):
            k = i & -i
            row[i] = row[i-k] | (1<<gen[k.bit_length()-1])
        masks.append(row)
    for B in range(1,1<<n,2):
        seen,queue,used = {B},[B],B
        ok = True
        while ok and queue:
            x = queue.pop()
            for g in masks:
                y = g[x]
                if y in seen:
                    continue
                if y & used:
                    ok = False
                    break
                queue.append(y)
                seen.add(y)
                used |= y
        if ok:
            assert used==(1<<n)-1
            yield B


for d,h in [(2,2),(2,3),(2,4),(3,2),(4,2)]:
    found = list(blocks(d,h))
    assert found==[(1<<(d**j))-1 for j in range(h+1)]
    print("degree",d,"depth",h,"subsets",1<<(d**h-1),"block sizes",[bin(b).count("1") for b in found])
# A transitive group alone need not give prefix blocks.
assert all({(i+t)%4 for i in (0,2)} in ({0,2},{1,3}) for t in range(4))
print("Control: a cyclic four-leaf action admits the non-prefix block {0,2}.")
