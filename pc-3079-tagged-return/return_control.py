"""Independent check of the tagged-spin coefficient via four displaced counting cuts."""
import json
from math import pi, sqrt
import numpy as np

from verify import direct_two_time


def crossing_return(U, cut, p):
    # For a,b in {0,1}, count the difference between occupations strictly
    # left of cut+a after propagation and strictly left of cut+b before it.
    # Subtracting all four characteristic functions isolates the two endpoints.
    size = len(U)
    count = 2 * size + 3
    field = 2 * pi * (np.arange(count) + .5) / count
    sine_squared = np.sin(field / 2) ** 2
    chars = {}
    for a, b in [(0, 0), (0, 1), (1, 0), (1, 1)]:
        s = np.linalg.svd(U[:cut+a, :cut+b], compute_uv=False)
        taus = np.clip(1 - s*s, 0., 1.)
        pairs = np.exp(np.log1p(-4*p*(1-p)*taus[:, None]*sine_squared).sum(axis=0))
        if a != b:
            pairs = pairs * ((1-p) + p*np.exp(1j*(a-b)*field))
        chars[a,b] = pairs
    mixed = (chars[1,1] - chars[1,0] - chars[0,1] + chars[0,0]) / (4*sine_squared)
    assert np.max(np.abs(mixed.imag)) < 1e-8
    return mixed.mean().real


def calculate(size, times):
    # Open boundaries, single-particle amplitudes J1 = 1, J2 = 1/2.
    h = np.diag(np.ones(size-1), 1) + np.diag(np.ones(size-2)/2, 2)
    vals, vectors = np.linalg.eigh(h+h.T)
    out = []
    for t in times:
        u = (vectors * np.exp(-1j*t*vals)) @ vectors.T
        value = crossing_return(u, size//2, 2/3)
        if size == 5:
            _, control = direct_two_time(u, 2/3, size//2)
            assert abs(control-value) < 1e-11
        out.append(value)
    return np.asarray(out)


if __name__ == "__main__":
    calculate(5, [.125, .68, 1.74])
    times = np.array([5., 10., 20., 40., 70.])
    first = calculate(321, times)
    second = calculate(401, times)
    # Paths can reflect from the boundaries at the latest time; verify actual
    # size dependence and report it, instead of identifying either box with Z.
    assert np.max(np.abs(first-second)) < 5e-4
    prediction = 2 / (3 * sqrt(5))
    assert abs(second[-1]*sqrt(times[-1])/prediction - 1) < .025
    print(json.dumps({"sites": [321,401], "times": times.tolist(),
                      "tagged_spin_return_larger_box": second.tolist(),
                      "sqrt_time_times_return": (np.sqrt(times)*second).tolist(),
                      "asymptotic_prediction": prediction,
                      "largest_box_difference": float(np.max(np.abs(first-second))),
                      "small_box_exact_enumeration_crosscheck": "passed"}, indent=2))
