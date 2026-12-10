"""Replay the independent-arm identities and five-photon occupation calculations."""
from collections import defaultdict
from itertools import combinations_with_replacement, permutations
from math import sqrt
from pathlib import Path
import json

import numpy as np
import sympy as sp


def validate_identities():
    root = sp.sqrt(2)
    t, b, d = 1 - root, 2 ** (-sp.Rational(1, 4)), sp.Rational(1, 2)
    magnitudes = (d, t * d + b**2, t**2 * d + 2 * t * b**2)
    assert [sp.simplify(a) for a in magnitudes] == [d, d, -d]
    signal_helper = sp.Matrix([[t, b], [b, d]])
    z = sp.Symbol("z")
    assert sp.simplify(signal_helper.charpoly(z).as_expr() -
                       (z - 1) * (z - (d - root))) == 0
    # Real splitting amplitudes after removable input and output phases.
    r = sp.Symbol("r", real=True)
    assert sp.solve(r**2 - (1 - r**2), r) == [-root/2, root/2]
    assert (d**2)**2 == sp.Rational(1, 16) < sp.Rational(2, 27)
    trans = sp.Symbol("t", positive=True)
    loss = 1-trans**2
    for n in range(5):
        f = trans**(n+1) - n*loss*trans**(n-1)
        g = trans*(trans - loss/trans)**n
        assert sp.cancel((g-f)/loss**2).subs(trans, 1) == n*(n-1)//2


def exact_five_photon_gate():
    # Full amplitudes from permanents in Q(2^(1/4)). The two vacuum ports in
    # the dilation have no input or output occupation in the selected branch.
    r = 2**sp.Rational(1,4)
    field = sp.QQ.algebraic_field(r)
    root, b = r**2, 1/r
    unit = sp.eye(7)
    for signal,helper in ((1,4),(3,5)):
        unit[signal, signal],unit[helper,helper] = 1-root,sp.Rational(1,2)
        unit[signal,helper] = unit[helper,signal] = b
    c = sp.eye(7)
    c[1,1],c[1,3],c[3,1],c[3,3] = 1/root,1/root,1/root,-1/root
    reduced = c.T*unit*c
    u = [[field.from_sympy(sp.expand(z)) for z in row] for row in reduced.tolist()]
    # Check that the public circuit file encodes this exact matrix.
    circuit = json.loads((Path(__file__).parent / "submission" / "circuit.json").read_text())
    assert circuit["polynomial"] == [-2, 0, 0, 0, 1]
    interval = circuit["interval"]
    assert 0 < interval["lower"] < interval["upper"]
    scaled_two = 2 << (4 * interval["bits"])
    assert interval["lower"]**4 < scaled_two < interval["upper"]**4
    for exact_row, encoded_row in zip(u, circuit["matrix"], strict=True):
        for exact, (real, imag) in zip(exact_row, encoded_row, strict=True):
            assert not any(imag)
            numerator = sum((a*r**j for j, a in enumerate(real)), sp.S.Zero)
            assert field.from_sympy(numerator/circuit["denominator"]) == exact
    quarter = field.from_sympy(sp.Rational(1,4))
    for a in (0,1):
        for b in (2,3):
            columns = a,b,4,5,6
            for i,j in combinations_with_replacement(range(4),2):
                permanent = field.zero
                for order in permutations(columns):
                    term = field.one
                    for row,col in zip((i,j,4,5,6),order):
                        term *= u[row][col]
                        if not term:
                            break
                    permanent += term
                # The only target amplitudes have distinct output rails, so the
                # extra sqrt(2) normalization on a bunched output divides zero.
                expected = field.zero
                if (i,j) == (a,b):
                    expected = -quarter if (a,b) == (1,3) else quarter
                assert permanent == expected


def known_circuit():
    # Columns are inputs. Helpers 4,5,6 contain one photon each. 7,8 are vacuum.
    root = sqrt(2)
    arm = np.array([[1-root, 2**(-0.25), sqrt(3/root-2)],
                    [2**(-0.25), 0.5, 0.5-1/root],
                    [sqrt(3/root-2), 0.5-1/root, root-0.5]])
    np.testing.assert_allclose(arm.T @ arm, np.eye(3), atol=2e-15)
    coupler = np.eye(9)
    coupler[np.ix_([1, 3], [1, 3])] = np.array([[1, 1], [1, -1]])/root
    arms = np.eye(9)
    for idx in ([1, 4, 7], [3, 5, 8]):
        arms[np.ix_(idx, idx)] = arm
    return coupler.T @ arms @ coupler


def create_state(columns):
    modes = len(columns[0])
    state = {(0,) * modes: 1.0}
    for column in columns:
        next_state = defaultdict(complex)
        for occupation, amplitude in state.items():
            for j, entry in enumerate(column):
                if entry == 0:
                    continue
                out = list(occupation)
                out[j] += 1
                next_state[tuple(out)] += amplitude * entry * sqrt(out[j])
        state = next_state
    return state


def heralded(state):
    modes = len(next(iter(state)))
    outcome = (1, 1, 1) + (0,) * (modes - 7)
    return {x[:4]: c for x, c in state.items() if x[4:] == outcome}


def one_body(state):
    # Vectors formed by annihilating each mode. Their Gram matrix is the 1-RDM.
    modes = len(next(iter(state)))
    remainder = {}
    for occupation, amplitude in state.items():
        for i, n in enumerate(occupation):
            if n:
                x = list(occupation)
                x[i] -= 1
                v = remainder.setdefault(tuple(x), np.zeros(modes, dtype=complex))
                v[i] += sqrt(n) * amplitude
    matrix = np.stack(list(remainder.values()), axis=1)
    return matrix @ matrix.conj().T


def verify_gate(unitary):
    for a in (0, 1):
        for b in (2, 3):
            state = create_state([unitary[:, j] for j in (a, b, 4, 5, 6)])
            selected = heralded(state)
            for i, j in combinations_with_replacement(range(4), 2):
                counts = tuple((i == k) + (j == k) for k in range(4))
                ideal = (-1 if (a, b) == (1, 3) else 1)/4 if (i, j) == (a, b) else 0
                assert abs(selected.get(counts, 0) - ideal) < 1e-12


def probe(unitary, phase_a, phase_b, exact):
    m = len(unitary)
    a = (unitary[:, 0] + phase_a * unitary[:, 1])/sqrt(2)
    b = (unitary[:, 2] + phase_b * unitary[:, 3])/sqrt(2)
    helpers = unitary[:, 4:7]
    columns = np.column_stack([a, b, helpers])
    state = create_state(columns.T)
    assert abs(sum(abs(v)**2 for v in state.values())-1) < 1e-12
    marginal = one_body(state)
    np.testing.assert_allclose(marginal, columns @ columns.conj().T, atol=1e-12)
    selected = heralded(state)
    p = sum(abs(c)**2 for c in selected.values())
    conditional = one_body(selected)
    assert np.linalg.eigvalsh(marginal[:4, :4] - conditional)[0] > -1e-12
    sigma2 = np.linalg.svd(helpers[:4], compute_uv=False)[1]
    if exact:
        assert abs(p-1/16) < 1e-12
        np.testing.assert_allclose(conditional, p*np.eye(4)/2, atol=1e-12)
        assert p <= 2*sigma2**2 + 1e-12
    assert m >= 7


def full_branch(matrix, helpers):
    # Rows and columns are all normalized two-photon signal occupations.
    pairs = list(combinations_with_replacement(range(4), 2))
    counts = [tuple((i == k)+(j == k) for k in range(4)) + (1,)*len(helpers)
              for i,j in pairs]
    branch = np.empty((len(pairs),len(pairs)), dtype=complex)
    for col,(i,j) in enumerate(pairs):
        output = create_state([matrix[:,k] for k in (i,j,*helpers)])
        branch[:,col] = [output.get(c,0)/(sqrt(2) if i == j else 1) for c in counts]
    return branch


def verify_replacement(rng):
    for eps in (0.5, 0.17, 0.01, 0.003):
        pre, post = [np.linalg.qr(rng.normal(size=(6,6)) +
                                 1j*rng.normal(size=(6,6)))[0] for _ in range(2)]
        t = sqrt(1-eps)
        pre7,post7 = np.eye(7,dtype=complex),np.eye(7,dtype=complex)
        pre7[:6,:6],post7[:6,:6] = pre,post
        coupler = np.eye(7)
        coupler[np.ix_([0,6],[0,6])] = [[t,-sqrt(eps)],[sqrt(eps),t]]
        original = post7 @ coupler @ pre7
        surrogate = post @ np.diag([t-eps/t]+[1]*5) @ pre
        surrogate[:,4] *= t
        k3 = full_branch(original,(4,5,6))
        k2 = full_branch(surrogate,(4,5))
        error = np.linalg.norm(k3-k2,ord=2)
        assert 0 < error < 6*t*eps**2 + 1e-13
        print(f"Bypass loss {eps:.3f}: full branch difference {error:.9g}, "
              f"certified ceiling {6*t*eps**2:.9g}.")


if __name__ == "__main__":
    validate_identities()
    exact_five_photon_gate()
    unitary = known_circuit()
    verify_gate(unitary)
    rng = np.random.default_rng(93557)
    for j in range(8):
        u = unitary if j < 4 else np.linalg.qr(
            rng.normal(size=(7, 7)) + 1j*rng.normal(size=(7, 7)))[0]
        phases = np.exp(1j*rng.uniform(0, 2*np.pi, 2))
        probe(u, *phases, exact=j < 4)
    print("All 40 five-photon permanents verified in Q(2^(1/4)); success 1/16.")
    print("Eight normalized five-photon probes passed independent occupation and herald tests.")
    verify_replacement(rng)
