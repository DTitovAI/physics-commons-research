"""Verify the tighter finite certificate from the first Schur run and compare the lemma to direct matrices."""
import json
from pathlib import Path

import numpy as np
from flint import arb, ctx
from scipy.linalg import eigvalsh

from verify import explicit_outer, real


def square_root(matrix):
    eigs, vectors = np.linalg.eigh(matrix)
    assert eigs.min() > 0
    return (vectors * np.sqrt(eigs)) @ vectors.conj().T


def dense_checks():
    rng = np.random.default_rng(144213)
    cases = 0
    for dimension in (2, 3, 4, 7, 12, 20):
        parity = np.diag([(-1.)**k for k in range(dimension)])
        for retained in sorted({1, dimension//2, dimension-1}):
            jp = parity[:retained,:retained]
            for eps_scale in (1., .1, .005, .0001):
                # Scale rows before forming the Gram state to exercise small leakage.
                data = rng.normal(size=(dimension,2*dimension)) + 1j*rng.normal(size=(dimension,2*dimension))
                data[retained:] *= np.sqrt(eps_scale)
                state = data @ data.conj().T
                state /= state.trace().real
                ratio = eigvalsh(parity @ state @ parity, state)[-1]
                b = square_root(state[:retained,:retained])
                s = square_root(state)
                omitted = state[retained:,retained:].trace().real
                compressed = (b @ b - b @ jp @ b @ jp).trace().real
                deficit = 1 - (s @ parity @ s @ parity).trace().real
                assert deficit <= compressed + (np.sqrt(ratio)+3)*omitted + 2e-12
                cases += 1
    return cases


def reread():
    data = json.loads(Path(__file__).with_name("finite-16384-original.json").read_text())
    assert (data["first_block"],data["error_probability"],data["arb_bits"],
            data["dicke_cutoff"], data["retained_sector_interval"]) == (16384,"2673/20000",224,125,[1603,2775])
    old = arb(data["one_minus_eve_affinity_upper"])
    leakage = arb(data["discarded_probability_upper"])
    bob = arb(data["one_minus_bob_affinity"])
    projected = (old.upper().sqrt()/2 - (3*leakage.lower()).sqrt()).upper()
    assert projected > 0 and leakage.lower() > 0
    likelihood = (real(data["latent_mean"])*real(data["grid_spacing"])
                  * data["grid_radius_in_steps"] / real(data["latent_variance"])).exp()
    eve = (4*projected**2 + (likelihood+3)*leakage.upper()).upper()
    margin = (bob-eve).lower()
    outer = explicit_outer(bob,eve)
    assert margin > real("0.00000961") and outer["even_outer_length"] == 2097152
    return {"first_block":data["first_block"],"q":data["error_probability"],
            "eve_deficit_upper":eve.str(18),"affinity_advantage_lower":margin.str(18),
            "outer":outer,"direct_matrix_checks":dense_checks()}


if __name__ == "__main__":
    ctx.prec = 224
    print(json.dumps(reread(),indent=2))
