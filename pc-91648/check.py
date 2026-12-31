"""Exact finite comparison for PC-91648. Standard-library Python >=3.9."""
from math import lcm, comb
from fractions import Fraction

def grow(n):
    m = n + 1
    D = lcm(*range(1, m + 1))
    # An entry in state h, column x is a histogram of the maximizing
    # prefixes to the currently enabled vertex (x,h[x]).  0=E, 1=N.
    layer = {(0,) * m: {0: {0: 1}}}
    for t in range(m*m - 1):
        nxt = {}
        for h, hist in layer.items():
            active = [x for x in range(m) if h[x] < m and (x == 0 or h[x] < h[x-1])]
            assert set(active) == set(hist)
            q, rem = divmod(D, len(active))
            assert not rem
            for x in active:
                y = h[x]
                dst = nxt.setdefault(h[:x]+(y+1,)+h[x+1:], {})
                for u, a in hist.items():
                    if u != x:  # remains available, so its parent stays unchanged
                        target = dst.setdefault(u, {})
                        for word, mass in a.items():
                            target[word] = target.get(word, 0) + q*mass
                # A newly enabled vertex has the vertex just added as parent.
                for u, bit in ((x,1), (x+1,0)):
                    if u == x and not (y < n and (not x or h[x-1] > y+1)):
                        continue
                    if u == x+1 and not (x < n and h[u] == y):
                        continue
                    target = dst.setdefault(u, {})
                    for word, mass in hist[x].items():
                        v = 2*word+bit
                        target[v] = target.get(v, 0) + q*mass
        layer = nxt
    assert list(layer) == [(m,)*n+(n,)]
    hist = next(iter(layer.values()))[n]
    denom = D**(m*m-1)
    assert sum(hist.values()) == denom and len(hist) == comb(2*n,n)
    c = (1<<n)-1
    mask = (1<<(2*n))-1
    top = max(hist.values())
    assert {k for k,a in hist.items() if a == top} == {c,mask^c}
    return hist,denom

def report(n):
    h, den = grow(n)
    c = (1<<n)-1
    second = max((p for p in h.values() if p != h[c]), default=0)
    for x,p in h.items():
        s = format(x,'0%db'%(2*n))
        assert h[int(s[::-1],2)] == h[((1<<(2*n))-1)^x] == p
    print("n",n,"paths",len(h),"corner",Fraction(h[c],den),
          "max noncorner/corner" if n>1 else "no noncorner",
          Fraction(second,h[c]) if n>1 else "-",flush=True)

if __name__ == '__main__':
    for n in range(1,9):
        report(n)
