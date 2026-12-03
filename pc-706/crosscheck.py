"""Independent time-domain check. Integrate a generic history by steps and time its crossings."""
import json
import math

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from fourier import center


def time_domain(alpha, duration=240, tail=45):
    # z = log(1+y). The generic constant initial history is independent of the Fourier solver.
    history = lambda t: 0.35
    initial = 0.35
    upcrossings = []

    def up(t, z):
        return z[0]

    up.direction = 1
    for day in range(duration):
        def delayed_rhs(t, z):
            return [-alpha * math.expm1(float(np.asarray(history(t - 1)).item()))]

        sol = solve_ivp(delayed_rhs, (day, day+1), [initial], method="DOP853",
                        rtol=2e-12, atol=2e-13, max_step=0.15, events=up, dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        upcrossings.extend(float(t) for t in sol.t_events[0] if t > duration-tail)
        history = sol.sol
        initial = sol.y[0, -1]
    assert len(upcrossings) >= 5
    return np.diff(upcrossings)[-4:]


def main():
    output = []
    for alpha in (1.7, 1.85, 2.0):
        periods = time_domain(alpha)
        def discrepancy(r):
            tau, omega = center(20, r)[:2]
            return omega/tau - alpha
        amplitude = brentq(discrepancy, 0.2, 0.65)
        omega = center(20, amplitude)[1]
        predicted = 2*math.pi/omega
        error = float(max(abs(periods-predicted)))
        assert error < 3e-8
        output.append(dict(alpha=alpha, fourier_period=predicted,
                           last_four_crossing_intervals=list(periods),
                           largest_absolute_difference=error))
    return output


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
