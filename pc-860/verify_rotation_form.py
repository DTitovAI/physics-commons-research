"""Verify the Pauli-rotation branch identity by exact direct action on basis kets."""
from itertools import product
import json


def all_triples():
    # The entries are (output bit, exponent of i). Direct Hermitian I, X, Z, Y.
    one_qubit = {
        (0, 0): ((0, 0), (1, 0)),
        (1, 0): ((1, 0), (0, 0)),
        (0, 1): ((0, 0), (1, 2)),
        (1, 1): ((1, 1), (0, 3)),
    }
    action = {}
    phase = {}
    for p in range(1, 64):
        x, z = p & 7, p >> 3
        phase[p] = (x & z).bit_count()
        for value in range(8):
            target, exponent = 0, 0
            for bit in range(3):
                k, e = one_qubit[x >> bit & 1, z >> bit & 1][value >> bit & 1]
                target |= k << bit
                exponent += e
            action[p, value] = target, exponent % 4
    counts = [0] * 4
    for p, q, r in product(range(1, 64), repeat=3):
        xs = (p & 7, q & 7, r & 7)
        es = (phase[p], phase[q], phase[r])
        crosses = tuple(2 * (((s >> 3) & x).bit_count() % 2)
                        for s, x in [(q, xs[0]), (r, xs[0]), (r, xs[1])])
        visited = set()
        for bits in range(8):
            a, b, c = bits & 1, (bits >> 1) & 1, (bits >> 2) & 1
            target, exponent = 0, 0
            for enabled, axis in zip((a, b, c), (p, q, r)):
                if enabled:
                    target, e = action[axis, target]
                    exponent += e
            expected = (a*es[0] + b*es[1] + c*es[2] + a*b*crosses[0] +
                        a*c*crosses[1] + b*c*crosses[2])
            assert exponent % 4 == expected % 4
            assert target == (a*xs[0]) ^ (b*xs[1]) ^ (c*xs[2])
            visited.add(target)
        assert len(visited) in (1,2,4,8)
        counts[len(visited).bit_length()-1] += 1
    assert sum(counts) == 63**3
    return {'ordered_triples':sum(counts),'branches_checked':8*sum(counts),
            'triples_by_independent_flip_rank':counts}


if __name__ == '__main__':
    print(json.dumps(all_triples(), indent=2))
