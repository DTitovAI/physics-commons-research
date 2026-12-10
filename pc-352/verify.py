"""Check the trial projector, a global lower bound, and the two endpoint obstructions."""
import json
import sys
from fractions import Fraction as Q
from math import ceil
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from shells import OrbitChain


# Each pair is (1000*eta, 10^8*lambda) at one interior rung.
# The assertions below certify these trial numbers without relying on eigensolver output.
WITNESSES = [
    (245, -14260915), (361, -25304346), (416, -31524028), (432, -33934871),
    (433, -34159709), (435, -33486875), (440, -32227337), (440, -29996763),
    (425, -26357567), (393, -21658832), (377, -19601227), (412, -23818205),
    (438, -28151367), (440, -30698194), (427, -31808610), (283, -18809096),
    (1940, -182482687), (483, -38038376), (463, -35315830), (396, -28040421),
    (265, -15694603),
]


def matmul(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def positive_real_spectrum(a):
    """Newton identities give det(t I + a). Its eigenvalues are independently known to be real."""
    power = a
    traces = [None]
    coefficients = [Q(1)]
    for j in range(1, len(a)+1):
        traces.append(trace(power))
        coefficient = sum((-1)**(i-1) * coefficients[j-i] * traces[i]
                          for i in range(1, j+1)) / j
        assert coefficient >= 0, (j, coefficient)
        coefficients.append(coefficient)
        if j < len(a):
            power = matmul(power, a)


def dual_linear_bound(chain, blocks):
    L = chain.length
    norms = [chain.dot(k, p, p) for k, p in enumerate(blocks)]
    total = Q(0)
    for k, p in enumerate(blocks):
        zero = [0]*len(p)
        prev_image = next_image = zero
        prev_gram = next_gram = zero
        if k > 0:
            prev_image = chain.apply(chain.down[k], blocks[k-1])
            prev_gram = chain.apply(chain.down[k], chain.apply(chain.up[k-1], p))
        if k < L:
            next_image = chain.apply(chain.up[k], blocks[k+1])
            next_gram = chain.apply(chain.up[k], chain.apply(chain.down[k+1], p))
        Dp = [u+v for u, v in zip(prev_gram, next_gram)]
        f = chain.fsa[k]
        columns = [p, Dp, prev_image, next_image, f]
        gram = [[chain.dot(k, u, v) for v in columns] for u in columns]
        c = [[Q(0) for _ in columns] for _ in columns]
        c[0][1] = c[1][0] = Q(1, norms[k])
        if k > 0:
            c[2][2] = Q(-2, norms[k-1])
        if k < L:
            c[3][3] = Q(-2, norms[k+1])
        if len(p) == 1:
            total += trace(matmul(c, gram))
            continue
        beta, cutoff = WITNESSES[k-2]
        eta, lam = Q(beta, 1000), Q(cutoff, 10**8)
        assert eta >= 0 and lam < 0
        c[4][4] = -eta / gram[4][4]
        shifted = matmul(c, gram)
        for i in range(len(shifted)):
            shifted[i][i] -= lam
        positive_real_spectrum(shifted)
        total += lam + Q(99, 100)*eta
    return total


def edge_bound(chain):
    """Check the two-deletion row sums and variance from the configuration geometry."""
    m = chain.length//2
    ones = [1]*len(chain.shells[2])
    af = chain.apply(chain.up[2], chain.apply(chain.down[3], ones))
    a_squared = 2*(m-1)
    for mask, value in zip(chain.shells[2], af):
        holes = mask ^ chain.neel
        indices = [j for j in range(chain.length) if (holes >> j) & 1]
        assert len(indices) == 2 and all(j % 2 for j in indices)
        adjacent = (indices[1]-indices[0]) in (2, chain.length-2)
        assert value == 3*(m-2) + adjacent
    dimension = chain.dot(2, ones, ones)
    prob = Q(2, m-1)
    variance = Q(chain.dot(2, af, af), dimension) - Q(chain.dot(2, af, ones), dimension)**2
    assert variance == prob*(1-prob)
    upper = 3*(m-2)+1
    return 2*variance / ((Q(upper**2, a_squared) + 2*upper)*(2*m+1))


def main():
    chain = OrbitChain(24)
    trial = chain.candidate(json.loads((HERE/"submission/tower.json").read_bytes()))
    leak, fidelity, losses, hops = chain.measure(trial)
    baseline = chain.measure(chain.fsa)[0]
    assert min(fidelity) >= Q(99, 100)
    F0 = 25*leak
    linear = dual_linear_bound(chain, trial)
    assert 0 < linear <= 2*F0
    lower = linear**2/(4*F0*25)
    assert Q(5003513, 10**8) < lower < leak < Q(55490949576, 10**12)
    assert lower/leak > Q(90168, 100000)
    general_lower = edge_bound(chain)
    for length in range(8, 24, 2):
        assert edge_bound(OrbitChain(length)) > 0
    return {
        "length": 24, "configurations": len(chain.index), "symmetry_orbits": sum(map(len, trial)),
        "reference_Q": ceil(10**12*baseline), "witness_Q": ceil(10**12*leak),
        "reference_leakage": float(baseline), "witness_leakage": float(leak),
        "leakage_reduction_percent": float(100*(1-leak/baseline)),
        "worst_squared_overlap": float(min(fidelity)), "worst_overlap_rung": fidelity.index(min(fidelity)),
        "universal_lower_rounded_down": "0.05003513", "dual_bound": float(lower),
        "lower_over_witness": float(lower/leak), "edge_only_lower": str(general_lower),
        "variance_exact": str(leak), "leakage_squared_by_rung": [str(x) for x in losses],
        "projected_hopping_squared": [str(x) for x in hops]
    }


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
