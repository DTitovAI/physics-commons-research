"""Exact brackets for the smallest common expansion of plotted duration bars, in ms."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
import json
from pathlib import Path

# (CDF plateau probability u, contribution w to D_2 in milliseconds).
# These rounded feasible candidates came from a grid search. Their validity is checked exactly.
LAWS = {
    12: [('0.00001', '.5730919'), ('.3847523', '.0403432'), ('.3882522', '.7394451')],
    32: [('0.00001', '.3312894'), ('.499', '1.4811594')],
    50: [('0.00001', '.1491796'), ('.2112558', '1.689437'), ('.2130057', '.1492704')],
}


def ranges(n, law):
    return sum(w*(1-u**n-(1-u)**n)/(2*u*(1-u)) for u, w in law)


def gap(n, k, law):
    return sum(w*comb(n, k)*u**k*(1-u)**(n-k)/(2*u*(1-u)) for u, w in law)


def envelope(rows, law):
    # On each three sizes, concavity bounds the middle expectation from below.
    def chord(triple):
        a, b, c = triple
        fraction = F(b['L']-a['L'], c['L']-a['L'])
        return ((1-fraction)*a['low_ms']+fraction*c['low_ms']-b['high_ms'])/2
    triple = max(combinations(rows, 3), key=chord)
    lower = max(F(0), chord(triple))
    upper = max(max(ranges(row['L']+1, law)-row['high_ms'],
                    row['low_ms']-ranges(row['L']+1, law)) for row in rows)
    return lower, upper, tuple(r['L'] for r in triple)


if __name__ == '__main__':
    data = json.loads((Path(__file__).parent/'fig5.json').read_text(), parse_float=F)
    assert len(data) == 48 and sum('low_ms' in r for r in data) == 44
    for limit, witness in LAWS.items():
        law = [(F(u), F(w)) for u, w in witness]
        low, high, triple = envelope([r for r in data if r['L']<=limit and 'low_ms' in r], law)
        assert 0 <= high-low < F(4, 1000)
        lower_print = (low*10**6).__floor__()/10**6
        upper_print = (high*10**6).__ceil__()/10**6
        print(f'L up to {limit}: {lower_print:.6f} <= expansion <= {upper_print:.6f} ms; chord {triple}')
        for n in range(3, 18):
            assert (ranges(n, law)-ranges(n-1, law))*n == gap(n, 1, law)+gap(n, n-1, law)
        for n, m in [(2, 3), (4, 8), (5, 15), (16, 26)]:
            for k in range(1, n):
                predicted = sum(F(comb(j,k)*comb(m-j,n-k),comb(m,n))*gap(m,j,law)
                                for j in range(k,m-n+k+1))
                assert gap(n,k,law) == predicted
