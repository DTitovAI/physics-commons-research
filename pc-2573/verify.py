"""Reproduce arithmetic bounds and independent numerical checks. Requires Python 3 and NumPy."""

from fractions import Fraction
import json
import math

import numpy as np


def dicke_certificate():
    q, t = Fraction(6, 25), Fraction(4, 25)
    denominator = 1 + q * (1 + t)
    z = -q * (1 + 2 * t) / denominator
    cx, cy = 1 + 2 * t + z * (1 + t), 2 + z
    a = (cx * (1 + q) - (1 + z)) / (1 + t)
    b_squared, c = cy**2 * (1 + q), q * (2 - z)
    upper_a = Fraction(729, 250)
    k, j = Fraction(123, 100), Fraction(82, 25)
    squared_b = 4 * (1 + q) / (1 + t)
    squared_c = 6 * q**2 * (1 + q)**2 / (1 + t)
    margins = {
        "upper_A_squared": upper_a**2 - 6 * (1 + q)**3 / (1 + t)**2,
        "drift_quadratic": j * (j - upper_a) - (squared_b + squared_c) / 4,
        "diffusion_quadratic": k * (k - a) - b_squared / 4,
        "diffusion_last_diagonal": k - c,
    }
    f = Fraction(761, 1000)
    slack = 1 - denominator * f
    margin = q * f - k * slack
    margins["excluded_endpoint"] = margin**2 - j * slack / 4
    assert all(value > 0 for value in margins.values())
    assert cx > 0 and cy > 0 and margin > 0 and slack > 0
    assert 1 / denominator == Fraction(625, 799)
    assert margins["excluded_endpoint"] == Fraction(101328467209, 3906250000000000)
    return {"previous_bound": str(1 / denominator), "new_bound_strict": str(f),
            "exact_margins": {key: str(value) for key, value in margins.items()}}


def random_state(rng, d, rank):
    a = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
    rho = a @ a.conj().T
    return rho / np.trace(rho)


def dissipator(op, rho):
    square = op.conj().T @ op
    return op @ rho @ op.conj().T - (square @ rho + rho @ square) / 2


def dicke_matrix_checks(rng):
    levels = np.arange(-2, 3)
    h = np.sqrt((2 - levels[:-1]) * (3 + levels[:-1]))
    down = np.diag(h, 1)
    up = down.T
    jx, jy, jz = (up + down) / 2, (up - down) / (2j), np.diag(levels)
    q, t, gamma, kappa = 6 / 25, 4 / 25, 0.2, 2.
    zstar = -q * (1 + 2*t) / (1 + q*(1+t))
    op_x = np.diag([0, 1, -q, 0, 0])
    max_residual = 0.
    for index in range(1000):
        rho = random_state(rng, 5, 1 + index % 5)
        if index < 5:
            rho = np.diag(np.eye(5)[index]).astype(complex)
        amplitude, theta = rng.random(), rng.random() * 2 * np.pi
        ham = amplitude * (math.cos(theta) * jx + math.sin(theta) * jy)
        drift = (-1j * (ham @ rho - rho @ ham)
                 + gamma * dissipator(down, rho) + kappa * dissipator(jz, rho))
        p = rho.diagonal().real
        z = levels @ p
        changes = 2 * np.imag(np.diag(ham, 1) * np.diag(rho, -1))
        currents = changes + gamma * h**2 * p[1:]
        alignment = -changes / h
        rad = gamma * h
        bracket = p[:-1] - 2*rad*alignment + rad**2*p[1:]
        assert np.all(np.abs(alignment) <= np.sqrt(p[:-1]*p[1:]) + 1e-13)
        assert np.all((currents/h)**2 <= p[1:]*bracket + 1e-13)
        x, y = p[1] - q*p[2], p[0] - t*p[1]
        z_from_slack = (zstar - (1+2*t+zstar*(1+t))*x - (2+zstar)*y
                        + (1-zstar)*p[3] + (2-zstar)*p[4])
        noise_z = np.sqrt(kappa) * (jz @ rho + rho @ jz - 2 * z * rho)
        residuals = [
            np.max(np.abs(currents - np.cumsum(drift.diagonal().real)[:-1])),
            abs(np.trace(op_x @ drift) - ((1+q)*currents[1]-currents[0]-q*currents[2])),
            abs(np.trace(op_x @ noise_z) + 2*np.sqrt(kappa)*(p[1]+z*x)),
            abs(z - z_from_slack),
        ]
        max_residual = max(max_residual, *residuals)
    assert max_residual < 1e-12
    return {"states_and_drives": 1000, "maximum_matrix_identity_residual": float(max_residual)}


def ghz_optimum(rate):
    lo, hi = 0., math.pi/2
    for _ in range(80):
        w = (lo + hi) / 2
        if math.tan(w) - w < 1 / rate:
            lo = w
        else:
            hi = w
    w = (lo + hi) / 2
    return (math.pi/2-w)/2, (1 + math.sin(w)/(1+rate*w))/2


def hjb_check(rate):
    """Integrate the proposed derivative, then independently evaluate the jump generator."""
    length = math.pi/2
    a, g = ghz_optimum(rate)
    delta = 2*g-1
    x = np.linspace(0, length, 16385)
    y = np.minimum(x, length-x)
    outer = y < a
    hprime = np.cos(x)**2 - math.cos(a)**2 + rate*delta*(x-a)
    distance, start = a-y[outer], y[outer]
    phase = -2*rate + 2j
    integral = (-math.sin(2*a)*np.expm1(-2*rate*distance)/(2*rate)
                - np.imag(np.exp(2j*start) * np.expm1(phase*distance) / phase))
    hprime[outer] = integral - delta*(x[outer] > length/2)
    h = np.zeros_like(x)
    h[1:] = np.cumsum((hprime[:-1]+hprime[1:])*(x[1]-x[0])/2)
    residual = np.cos(x)**2 + np.abs(hprime) + rate*(h[::-1]-h) - g
    error = float(np.max(np.abs(residual)))
    assert error < 1e-7
    return error


def grid_control(rate, cells):
    """Independent uniformized finite-state MDP. Both drive directions and hold are available."""
    x = np.linspace(0., math.pi/2, cells+1)
    speed_rate = 1/(x[1]-x[0])
    uniform_rate = 2*(speed_rate+rate)
    reward = np.cos(x)**2
    v = np.zeros_like(x)
    for iteration in range(1, 100001):
        neighbor = v.copy()
        neighbor[1:] = np.maximum(neighbor[1:], v[:-1])
        neighbor[:-1] = np.maximum(neighbor[:-1], v[1:])
        increments = reward + speed_rate*(neighbor-v) + rate*(v[::-1]-v)
        low, high = float(increments.min()), float(increments.max())
        if high-low < 2e-8:
            break
        v += (increments-increments[0])/uniform_rate
    else:
        raise RuntimeError("Grid Bellman span did not converge")
    return {"cells": cells, "lower_discrete": low, "upper_discrete": high, "iterations": iteration}


def ghz_matrix_checks(rng):
    count = 0
    max_residual = 0.
    for n in (2, 3, 4):
        dim = 2**n
        complement = np.eye(dim)[:, ::-1]
        pi = (np.eye(dim) + complement)/2
        flips = [np.diag([1-2*((i>>j)&1) for i in range(dim)]) for j in range(n)]
        for _ in range(40):
            rho = random_state(rng, dim, dim)
            missed = rng.uniform(0.1, 2., size=n)
            drift = sum(u*(z @ rho @ z-rho) for u,z in zip(missed,flips))
            norms = np.array([np.linalg.norm(z@rho-rho@z)**2 for z in flips])
            assert min(norms) + 1e-12 >= 8*abs(rho[0, -1])**2
            max_residual = max(max_residual, float(abs(2*np.trace(rho@drift) + missed@norms)))
            p = np.trace(pi@rho).real
            for z in flips:
                assert abs(np.trace(pi @ z @ rho @ z) - (1-p)) < 1e-12
            count += 1
    assert max_residual < 1e-12
    return {"density_matrices": count, "maximum_purity_identity_residual": max_residual}


def main():
    rng = np.random.default_rng(2573)
    result = {"dicke": dicke_certificate(), "dicke_matrices": dicke_matrix_checks(rng),
              "ghz_matrices": ghz_matrix_checks(rng), "ghz_feedback": []}
    for rate in (0.25, 1., 4.):
        angle, exact = ghz_optimum(rate)
        grids = [grid_control(rate, size) for size in (40, 80, 160)]
        errors = [abs((g["lower_discrete"]+g["upper_discrete"])/2-exact) for g in grids]
        assert errors[-1] < 0.006 and errors[-1] < errors[0]
        result["ghz_feedback"].append({
            "Gamma_over_mu": rate, "holding_angle_radians": angle, "optimal": exact,
            "return_to_target": (1+1/(1+rate*math.pi/2))/2,
            "max_hjb_residual": hjb_check(rate), "discrete_models": grids,
        })
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
