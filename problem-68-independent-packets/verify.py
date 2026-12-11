"""Exact Fock expansion and an independent permanent calculation for the six-photon control."""
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
import json
from math import factorial, prod


def columns():
    """First 6 rows are signal rails, last 6 are three pairs of herald counters.

    Actual entries are the returned signs times 1/2 in the signal rows or
    1/sqrt(8) in herald rows.
    """
    out = []
    for j in range(3):
        for sign in (1, -1):
            following = (j + 1) % 3
            out.append({2*j: 1, 2*j+1: sign, 6+2*j: 1, 7+2*j: 1,
                        6+2*following: sign, 7+2*following: -sign})
    return out


U = columns()
denom = 4**3 * 8**3


def occupation_factor(modes):
    return prod(factorial(modes.count(k)) for k in set(modes))


def fock(tagged):
    """Multiply creation polynomials. Adding 12 marks the orthogonal internal mode."""
    state = {(): 1}
    for i, col in enumerate(U):
        nxt = defaultdict(int)
        for occ, weight in state.items():
            for port, sign in col.items():
                key = tuple(sorted((*occ, port + 12 * (i == tagged))))
                nxt[key] += weight * sign
        state = {key: a for key, a in nxt.items() if a}
    total = Fraction()
    heralds = defaultdict(lambda: [Fraction(), Fraction()])
    amplitudes = defaultdict(lambda: [0, 0])
    for occ, a in state.items():
        herald = tuple(x for x in occ if x % 12 >= 6)
        signal = tuple(x for x in occ if x % 12 < 6)
        norm = Fraction(a*a * occupation_factor(occ), 4**len(signal) * 8**len(herald))
        total += norm
        h = tuple(sorted(x % 12 for x in herald))
        if tuple((x-6)//2 for x in h) != (0, 1, 2):
            continue
        heralds[h][0] += norm
        ordered = sorted(signal, key=lambda x: (x % 12)//2)
        if [(x % 12)//2 for x in ordered] != [0, 1, 2]:
            continue
        bits = [x % 2 for x in ordered]
        if len(set(bits)) == 1:
            tags = tuple(x//12 for x in ordered)
            amplitudes[h, herald, tags][bits[0]] += a
    assert total == 1
    for (h, herald, _), (a, b) in amplitudes.items():
        phase = -(-1)**sum(x % 2 for x in h)
        heralds[h][1] += Fraction((a + phase*b)**2 * occupation_factor(herald), 2*denom)
    return state, heralds


@lru_cache(None)
def permanent(rows, cols):
    if not rows:
        return 1
    return sum(U[i].get(rows[0], 0) * permanent(rows[1:], cols[:j] + cols[j+1:])
               for j, i in enumerate(cols))


def crosscheck(tagged, state):
    """Independent row-repetition permanents for every accepted-pattern occupation,
    including dark patterns. Checks amplitudes with signs, not just probabilities.
    """
    count = 0
    for herald_bits in product(range(2), repeat=3):
        herald = tuple(6+2*i+b for i, b in enumerate(herald_bits))
        for signal in combinations_with_replacement(range(6), 3):
            ports = tuple(sorted((*signal, *herald)))
            if tagged is None:
                assert permanent(ports, tuple(range(6))) == state.get(ports, 0)*occupation_factor(ports)
                count += 1
                continue
            ordinary = tuple(i for i in range(6) if i != tagged)
            for port in sorted(set(ports)):
                pos = ports.index(port)
                unmarked = ports[:pos] + ports[pos+1:]
                key = tuple(sorted((*unmarked, port+12)))
                exact = U[tagged].get(port, 0) * permanent(unmarked, ordinary)
                assert exact == state.get(key, 0)*occupation_factor(key)
                count += 1
    return count


def verify():
    for i in range(6):
        for j in range(6):
            dot = sum(Fraction(U[i].get(p, 0)*U[j].get(p, 0), 4 if p<6 else 8) for p in range(12))
            assert dot == int(i == j)
    out = {}
    total = 0
    for tagged in [None, *range(6)]:
        state, heralds = fock(tagged)
        assert len(heralds) == 8 and len({tuple(v) for v in heralds.values()}) == 1
        total += crosscheck(tagged, state)
        p, target = (sum(values) for values in zip(*heralds.values()))
        vals = [str(p), str(target), str(target/p)]
        if tagged is None:
            assert vals == ["1/32", "1/32", "1"]
            out["all_matched"] = vals
        else:
            assert target < p
            if "one_orthogonal" in out:
                assert out["one_orthogonal"] == vals
            out["one_orthogonal"] = vals
    matched, tagged = ([Fraction(x) for x in out[k]] for k in ("all_matched", "one_orthogonal"))
    s = Fraction(9, 10)
    p = s*matched[0] + (1-s)*tagged[0]
    target = s*matched[1] + (1-s)*tagged[1]
    out["one_odd_squared_overlap_9_over_10"] = [str(p), str(target), str(target/p)]
    universal_ceiling = 1 - (1 - s) / (4 * (1 + 5 * s))
    assert universal_ceiling == Fraction(219, 220)
    assert target / p <= universal_ceiling
    out["universal_conditional_fidelity_ceiling_at_9_over_10"] = str(universal_ceiling)
    out["comparison_fields"] = ["herald_probability", "joint_GHZ_weight", "conditional_fidelity"]
    out["independent_signed_amplitudes"] = total
    out["tested_orthogonal_tag_positions"] = 6
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=2))
