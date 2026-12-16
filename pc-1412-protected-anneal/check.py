"""Exact binary checks in two CSS examples. Uses Python 3.10+."""
from itertools import combinations, product

def span(rows):
    words = [0]
    for row in rows:
        words += [w ^ row for w in words]
    assert len(set(words)) == 1 << len(rows)
    return words

def parity(w):
    return w.bit_count() & 1

def syndrome(e, rows, m, fine):
    x, z = e & ((1 << m) - 1), e >> m
    value = 0
    for i, row in enumerate(rows):
        value |= parity(x & row) << i
        value |= parity(z & row) << (len(rows)+i)
    if fine:
        value |= parity(z) << (m-1)
    return value

def errors(m, w):
    for loc in combinations(range(m), w):
        for tags in product((1, 1 << m, 1+(1 << m)), repeat=w):
            yield sum(q << i for q, i in zip(tags, loc))

def decode_table(rows, m, radius, fine):
    table = {}
    for w in range(radius+1):
        for e in errors(m,w):
            s = syndrome(e, rows, m, fine)
            table.setdefault(s,(w,e))
    return table

def golay():
    m = 23
    g = sum(1 << j for j in (0,1,5,6,7,9,11))
    D = span([g<<j for j in range(12)])
    rows = [(g ^ (g<<1)) << j for j in range(11)]
    X = set(span(rows))
    assert X == {w for w in D if not parity(w)}
    assert all(not parity(w&r) for w in D for r in rows)
    assert min(w.bit_count() for w in D if w) == 7
    assert (1<<m)-1 in D
    fine = decode_table(rows,m,3,True)
    coarse = decode_table(rows,m,3,False)
    assert len(fine) == len(coarse) == 50164
    assert all(coarse[s % (1<<(m-1))] == pair for s,pair in fine.items())
    print("pure CSS [23,1,7], fine and coarse unique low columns",len(coarse))
    count = 0
    for w, e in coarse.values():
        if w <= 2:
            for f in errors(m,1):
                out = syndrome(e^f, rows,m,False)
                wp, rep = coarse[out]
                assert rep == e^f and abs(wp-w)<=1
                count += 1
    print("single-site transitions checked through input weight 2",count)
    # All differences between true and rival classical codewords, and
    # all differences between true and received words after <=2+1 flips.
    for v in D[1:]:
        for wt in range(4):
            for positions in combinations(range(m),wt):
                f = sum(1<<i for i in positions)
                assert (v^f).bit_count() > wt
    print("nearest-word margin verified for all classical offsets through 3")

def steane():
    m = 7
    rows = [0b1010101,0b1100110,0b1111000]
    tables = []
    for fine in (False,True):
        table = decode_table(rows,m,7,fine)
        assert len(table) == (128 if fine else 64)
        moves = 0
        for s,(w,e) in table.items():
            enabled = 0
            for i in range(m):
                f = e & ((1<<i) | (1<<(i+m)))
                if f:
                    enabled += 1
                    assert table[s^syndrome(f,rows,m,fine)][0] == w-1
            assert enabled == w
            moves += enabled
        tables.append(table)
        print("Steane sectors",len(table),"enabled corrections",moves)
    assert all(tables[0][s%64][0]<=w for s,(w,_) in tables[1].items())
    return rows,tables

if __name__ == "__main__":
    golay()
    steane()
