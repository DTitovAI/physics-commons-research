"""Exact finite checks for the ASEP proof. No sampling or external packages."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import comb


def open_chain(q):
    @lru_cache(None)
    def weight(word):
        # Boundaries first, then DE -> qED + D + E.
        if not word:
            return F(1)
        if word.startswith('0'):
            return weight(word[1:])
        if word.endswith('1'):
            return weight(word[:-1])
        a, b = word.split('10', 1)
        return (q * weight(a + '01' + b) + weight(a + '1' + b)
                + weight(a + '0' + b))

    previous, last, count = F(1), F(1), 0
    for length in range(1, 8):
        weights = {''.join(s): weight(''.join(s)) for s in product('01', repeat=length)}
        flux = {s: F(0) for s in weights}
        for s, mass in weights.items():
            assert mass > 0

            def move(t, rate):
                flux[s] -= mass * rate
                flux[t] += mass * rate

            if s[0] == '0':
                move('1' + s[1:], 1)
            if s[-1] == '1':
                move(s[:-1] + '0', 1)
            for i in range(length - 1):
                pair = s[i:i+2]
                if pair[0] != pair[1]:
                    move(s[:i] + pair[::-1] + s[i+2:], 1 if pair == '10' else q)
        assert not any(flux.values())
        total = sum(weights.values())
        current = sum(x for s, x in weights.items() if s[0] == '0') / total
        assert current == previous / total
        assert (1 - q) / 4 <= current <= last
        count += len(weights)
        previous, last = total, current
    return count


def kernel(q, h, r, c):
    # Direct finite product in [BD], equations (1.4)-(1.5).
    value = term = F(1)
    for j in range(h):
        term *= q**(r+c) * (1-q**(j-h))
        value += term
    return value if c else (1-q**r) * value


def check_kernel(q):
    count = 0
    for h, r, c in product(range(12), range(12), range(2)):
        k = kernel(q, h, r, c)
        assert 0 <= k <= 1 and k + kernel(q, r, h, 1-c) == 1
        assert h <= r or k <= q**(h-r)
        count += 1
    return count


def scans(q, length):
    count = 0
    for steps in product([-1, 0, 1], repeat=length):
        h = top = 0
        dist = [F(1)]
        for inc in steps:
            if inc == 1:
                new = [F(0)] * (len(dist) + 1)
                for k, p in enumerate(dist):
                    if p:
                        assert k >= top >= h
                        new[k+1] += p * q**(k-h)
                        new[k] += p * (1-q**(k-h))
                dist = new
            h += inc
            top = max(top, h)
            assert sum(dist) == 1 and not any(dist[:top])
        for excess in range(1, length+1):
            assert sum(dist[top+excess:]) <= length * q**(excess-1)
        count += 1
    return count


def reflection():
    # Relative heights, with a double horizontal edge.
    weights = [1]
    for n in range(101):
        assert weights[0] == comb(2*n, n) - comb(2*n, n+2)
        nxt = [0] * (len(weights)+1)
        for j, w in enumerate(weights):
            if j:
                nxt[j-1] += w
            nxt[j] += 2*w
            nxt[j+1] += w
        weights = nxt


if __name__ == '__main__':
    assert __debug__, "run without -O"
    for q in (F(1, 5), F(1, 2), F(4, 5)):
        print("q =", q, "stationary states:", open_chain(q),
              "kernel triples:", check_kernel(q), "paths:", scans(q, 7))
    reflection()
    print("Reflection return sums through length 100 verified.")
    T, decay, error = F(9, 10), F(1, 20), F(3, 4)
    growth = 1/(1-T)
    gap = T - 2*decay
    assert gap > error and 1-T > decay
    assert growth*(1-T+decay) > 1 and growth*(error-F(1,2)) > 1
    print("Block exponents: gap =", gap, "summability powers =",
          growth*(1-T+decay), growth*(error-F(1,2)))
    print("Finite checks only. The almost sure conclusion uses the proof.")
