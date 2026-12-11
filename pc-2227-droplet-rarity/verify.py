"""Small exact-sector checks and a discretization check; Python 3 and NumPy."""
from fractions import Fraction
from itertools import combinations
from math import atan, factorial, pi, sqrt
import json
import numpy as np

PHASE = atan(pi)
DRESS = pi / 3


def modes(length):
    number = length // 2
    return (2 * np.arange(length) + int(number % 2 == 0)) * pi / length


def enumeration(length):
    number = length // 2
    angles = modes(length)
    table = list(combinations(range(length), number))
    occupations = np.array(table)
    weights = np.full(len(table), length ** (-float(number)))
    for left in range(number):
        for right in range(left):
            gap = angles[occupations[:, left]] - angles[occupations[:, right]]
            weights *= 4 * np.sin(gap / 2) ** 2
    energy = (2 * np.cos(angles[occupations] + PHASE)).sum(axis=1)
    current = (2 * np.sin(angles[occupations] + PHASE)).sum(axis=1) / length
    shell = abs(energy) <= length ** (2 / 3)
    atypical = shell & (abs(current - current[shell].mean()) >= 12 / 25)
    exact_ipr = Fraction(factorial(2 * number), 2**number * factorial(number) * length**number)
    assert abs(weights.sum() - 1) < 2e-12
    assert abs(weights @ weights / float(exact_ipr) - 1) < 2e-12
    order = np.argsort(energy)
    groups = np.split(order, np.flatnonzero(np.diff(energy[order]) > 1e-10)+1)
    if length in (5,7,11,13,17,19):
        assert len(groups) == len(table)
    else:
        assert len(groups) < len(table)
        assert all(np.ptp(current[group]) < 1e-12 for group in groups)
    return dict(length=length, configurations=len(table), energy_groups=len(groups), shell=int(shell.sum()),
                atypical_in_shell=int(atypical.sum()), shell_mass=round(float(weights[shell].sum()), 12),
                exact_ipr=str(exact_ipr), atypical_mass_given_shell=round(float(weights[atypical].sum()/weights[shell].sum()), 12))


def direct_spin_test(length):
    """Build the periodic spin Hamiltonian and local observable directly."""
    number = length // 2
    positions = list(combinations(range(length), number))
    masks = [sum(1 << x for x in pos) for pos in positions]
    index = {mask: i for i, mask in enumerate(masks)}
    translation = np.zeros((len(masks), len(masks)), dtype=complex)
    bond = np.zeros_like(translation)
    phases = []
    for i, mask in enumerate(masks):
        adjacent = 0
        for x in range(length):
            y = (x + 1) % length
            occupied, other = (mask >> x) & 1, (mask >> y) & 1
            adjacent += occupied * other
            if occupied and not other:
                row = index[mask ^ (1 << x) ^ (1 << y)]
                translation[row, i] = np.exp(1j * PHASE)
                if x == 0:
                    bond[row, i] = np.exp(1j * PHASE)
        phases.append(np.exp(1j * DRESS * adjacent))
    phases = np.asarray(phases)
    h = translation + translation.conj().T
    local = np.diag([(mask & 1) + ((mask >> 1) & 1) - 1 for mask in masks]) + 25/48 * (bond - bond.conj().T)/1j
    dressed_h = phases[:, None] * h * phases.conj()[None, :]
    dressed_o = phases[:, None] * local * phases.conj()[None, :]
    ev, vec = np.linalg.eigh(dressed_h)
    diag_o = (vec.conj() * (dressed_o @ vec)).sum(axis=0).real
    angles = modes(length)
    predicted_e, predicted_p, predicted_o = [], [], []
    for take in positions:
        selected = angles[list(take)]
        matrix = np.exp(-1j * np.outer(range(number), selected)) / sqrt(length)
        predicted_p.append(abs(np.linalg.det(matrix)) ** 2)
        predicted_e.append(2 * np.cos(selected + PHASE).sum())
        predicted_o.append(2*number/length - 1 + (25/48)*(2/length)*np.sin(selected + PHASE).sum())
    order = np.argsort(predicted_e)
    predicted_p = np.array(predicted_p)[order]
    predicted_o = np.array(predicted_o)[order]
    errors = [np.max(abs(ev - np.asarray(predicted_e)[order])),np.max(abs(diag_o - predicted_o))]
    for group in np.split(np.arange(len(ev)), np.flatnonzero(np.diff(ev)>1e-10)+1):
        errors.append(abs(sum(abs(vec[0,group])**2)-sum(predicted_p[group])))
        if len(group)>1:
            eig = vec[:,group]
            errors.append(np.max(abs(eig.conj().T@dressed_o@eig - predicted_o[group[0]]*np.eye(len(group)))))
    assert max(errors) < 1e-9
    assert abs(np.linalg.eigvalsh(dressed_o)).max() < 1 + 1e-12
    assert abs(dressed_o[0, 0] - 1) < 1e-12
    return {"length":length, "max_spectrum_projector_observable_errors_below":1e-9}


def lower_construction(length, amplitude=0.49):
    number = length // 2
    ang = modes(length)
    filling = number / length + amplitude * np.sin(ang + PHASE)
    cumulative = np.concatenate(([0.0], np.cumsum(filling)))
    take = np.diff(np.floor(cumulative + .5).astype(int))
    assert take.sum() == number and set(take) == {0, 1}
    selected = ang[take.astype(bool)]
    energy = float((2 * np.cos(selected + PHASE)).sum())
    current = float((2 / length * np.sin(selected + PHASE)).sum())
    log_weight = -number * np.log(length)
    for i, angle in enumerate(selected):
        log_weight += np.log(4 * np.sin((angle - selected[:i])/2)**2).sum()
    assert abs(energy) < 9
    return dict(length=length, energy=round(energy, 9), current=round(current, 9),
                log_weight_over_length_squared=round(float(log_weight/length**2), 9))


def counting_rate():
    grid = np.sin(2*pi*np.arange(10000)/10000)
    low,high=0.0,4.0
    for _ in range(60):
        t=(low+high)/2
        if (grid*np.tanh(t*grid)).mean() < 12/25:
            low=t
        else:
            high=t
    t=(low+high)/2
    approximate=t*12/25-float(np.log(np.cosh(t*grid)).mean())
    s=Fraction(6,5)
    lower=s*Fraction(12,25)-s**2/4+s**4/32-s**6/144
    assert lower == Fraction(260064,1000000)
    assert sum(Fraction(694,1000)**i/factorial(i) for i in range(7)) > 2
    assert Fraction(694,1000)*12/11-Fraction(1,2)<Fraction(258,1000)
    return {"legendre_saddle_approx":round(t,10),"rate_approx":round(approximate,10),
            "analytic_lower_bound":str(lower)}

if __name__ == "__main__":
    runs = [lower_construction(p) for p in (61, 251, 1021, 4093)]
    assert abs(runs[-1]["current"] - .49) < .001
    assert abs(runs[-1]["log_weight_over_length_squared"] + .49**2/4) < .001
    print(json.dumps({"counting_rate":counting_rate(), "direct_dressed_spin_checks":[direct_spin_test(p) for p in (5, 7, 8, 9, 10, 11)],
                      "all_subsets":[enumeration(p) for p in (5, 7, 8, 9, 11, 12, 13, 15, 17, 19)],
                      "rounded_sine_profiles":runs, "target_for_profiles":-.49**2/4}, indent=2))
