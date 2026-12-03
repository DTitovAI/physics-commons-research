"""Independent, floating-point time-domain control of two Wright period derivatives."""
import json
import math
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.integrate import solve_ivp

from crosscheck import time_domain


def sensitivities(alpha, duration):
    # z = log(1+y), u = d_alpha z, v = d_alpha^2 z, all at fixed physical time.
    initial = np.array([0.35, 0.0, 0.0])

    def history(t):
        return np.array([0.35, 0.0, 0.0])

    two_steps_back = one_step_back = history
    crossings = []

    def upward(t, state):
        return state[0]

    upward.direction = 1
    for day in range(duration):
        def rhs(t, state):
            z_delay, u_delay, v_delay = one_step_back(t-1)
            exp_delay = math.exp(z_delay)
            return [-alpha * math.expm1(z_delay),
                    -math.expm1(z_delay) - alpha*exp_delay*u_delay,
                    -2*exp_delay*u_delay - alpha*exp_delay*(v_delay+u_delay**2)]

        sol = solve_ivp(rhs, (day, day+1), initial, method="DOP853", rtol=2e-12,
                        atol=2e-13, max_step=0.12, events=upward, dense_output=True)
        if not sol.success:
            raise RuntimeError(sol.message)
        for t in sol.t_events[0]:
            if t < duration-45:
                continue
            state = sol.sol(t)
            z_t, u_t, _ = rhs(t, state)
            z_previous = one_step_back(t-1)[0]
            z_t_previous = -alpha*math.expm1(two_steps_back(t-2)[0])
            z_tt = -alpha*math.exp(z_previous)*z_t_previous
            t_alpha = -state[1]/z_t
            t_alpha_alpha = -(state[2]+2*u_t*t_alpha+z_tt*t_alpha**2)/z_t
            crossings.append((t,t_alpha,t_alpha_alpha))
        two_steps_back, one_step_back = one_step_back, sol.sol
        initial = sol.y[:, -1]
    intervals = np.diff(crossings, axis=0)[-3:]
    assert len(intervals) == 3
    return intervals


def compare(alpha):
    duration = 300
    intervals = sensitivities(alpha, duration)
    period, slope, curvature = intervals[-1]
    half_step = 0.008
    # Repeat the original scalar integration at independent parameter values.
    periods = [float(time_domain(alpha+j*half_step, duration, tail=65).mean())
               for j in (-2,-1,0,1,2)]
    left2, left, middle, right, right2 = periods
    slope_fd = (left2-8*left+8*right-right2)/(12*half_step)
    curvature_fd = (-left2+16*left-30*middle+16*right-right2)/(12*half_step**2)
    assert abs(middle-period) < 2e-8, (alpha, period, middle)
    assert abs(slope_fd-slope) < 3e-6, (alpha, slope, slope_fd)
    assert abs(curvature_fd-curvature) < 3e-5, (alpha, curvature, curvature_fd)
    assert np.max(np.abs(intervals-intervals[-1]), axis=0)[2] < 3e-6, (alpha, intervals)
    return dict(alpha=alpha, period=period, variational_slope=slope,
                variational_curvature=curvature, five_point_slope=slope_fd,
                five_point_curvature=curvature_fd)


def compare_with_fourier(row):
    # The floating-point period proposes the cell. Membership of the requested
    # alpha and the Fourier enclosure of its derivatives are checked with Arb.
    from flint import arb, ctx
    from frequency import BANDS, certify_cell, integer_bound, SCALE

    ctx.prec = 112
    centre = round(2*math.pi/row["period"]*10**7)
    band = next(b for b in BANDS if 10*b[1] <= centre <= 10*b[0])
    _, _, width_denominator, n, anchor = band
    ends, slope, curvature, _, _ = certify_cell(arb(centre)/10**7,
                                               arb(1)/(5*width_denominator), n, anchor)
    alpha = arb(str(row["alpha"]))
    assert ends[0] < alpha < ends[1]
    for name, enclosure in (("slope", slope), ("curvature", curvature)):
        for method in ("variational", "five_point"):
            assert enclosure.lower() < row[method+"_"+name] < enclosure.upper()
        row["fourier_"+name+"_enclosure"] = [integer_bound(enclosure, side)/SCALE
                                            for side in ("down", "up")]


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows = list(pool.map(compare, (1.7, 2.0, 2.5, 3.0, 3.5)))
    for row in rows:
        compare_with_fourier(row)
    print(json.dumps(rows, indent=2))
