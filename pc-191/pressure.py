"""Exact and independent numerical controls for the Breit pressure counterfamily."""
import json
import math
from fractions import Fraction as F

import numpy as np
from scipy.integrate import quad


SCALES = [F(1,5),F(1,3),F(1,2),F(3,4),F(1),F(3,2)]
BASE = F(1,8)


def solve_exact(matrix,rhs):
    a = [list(row)+[b] for row,b in zip(matrix,rhs)]
    for i in range(len(a)):
        j = next(k for k in range(i,len(a)) if a[k][i])
        a[i],a[j] = a[j],a[i]
        a[i] = [v/a[i][i] for v in a[i]]
        for k in range(len(a)):
            if k!=i:
                a[k] = [v-a[k][i]*w for v,w in zip(a[k],a[i])]
    return [row[-1] for row in a]


def features(scale):
    s = scale**2
    return [F(1), -4/s, (s/(s+F(1,16)))**4, (s/(s+F(1,2)))**4,
            s/3, s*s/6]


def exact_example():
    matrix = list(zip(*(features(s) for s in SCALES)))
    original = 6*BASE**5+sum(s**5 for s in SCALES)
    rows = []
    for root_scale in (100,10000,1000000):
        large = F(root_scale**2)
        epsilon = F(1,root_scale**9)
        increment = [epsilon*v for v in features(large)]
        correction = solve_exact(matrix,[-v for v in increment])
        for p,target in zip(matrix,increment):
            assert sum(v*c for v,c in zip(p,correction))+target==0
        assert min(1+c for c in correction)>0
        pressure = original+epsilon*large**5+sum(s**5*c for s,c in zip(SCALES,correction))
        rows.append({"large_scale":int(large), "uniform_difference_upper":float(
            epsilon+sum(abs(c) for c in correction)), "smallest_weight":float(min(1+c for c in correction)),
            "central_pressure_times_384piM":float(pressure), "central_pressure_ratio":float(pressure/original)})
    return {"fixed_observations":"F(0), F'(0), F(1/16), F(1/2), M0, M1",
            "exact_rational_constraints":6,"reference_pressure_times_384piM":float(original),
            "members":rows}


def smooth_example():
    # Replace each pole by a continuous band of scales u in [1,2].
    def quadrature(count):
        nodes,weights = np.polynomial.legendre.leggauss(count)
        u = 1.5+.5*nodes
        weights = .5*weights*(u-1)**4*(2-u)**4
        return u,weights/weights.sum()

    def features_at(a,rule):
        u,w = rule
        s = a*a*u
        return np.array([1,-4*(w/s).sum(), w@((s/(s+1/16))**4), w@((s/(s+.5))**4),
                         w@s/3,w@(s*s)/6])

    scales = np.array(SCALES,dtype=float)
    rule, replay = quadrature(64),quadrature(113)
    matrix = np.column_stack([features_at(s,rule) for s in scales])
    second_matrix = np.column_stack([features_at(s,replay) for s in scales])
    error = []
    for a in (1e4,1e8,1e12):
        epsilon = a**(-4.5)
        correction = np.linalg.solve(matrix,-epsilon*features_at(a,rule))
        assert min(1+correction)>0
        residual = max(abs(second_matrix@correction+epsilon*features_at(a,replay)))
        assert residual < 1e-12
        error.append(float(residual))
    # Integrate the momentum-space kernel independently, after removing its scale.
    u,w = rule
    radial = quad(lambda q:q**4*float(w@((u/(u+q*q))**4)),0,np.inf,epsabs=1e-12)[0]
    expected = math.pi/32 * (w@(u**2.5))
    assert abs(radial-expected)<1e-12
    return {"max_constraint_residual_with_second_quadrature":max(error),
            "scaled_pressure_integral":radial, "beta_integral_prediction":float(expected)}


def resolution_control():
    # D0/(3 M pi^(3/2) r^5) is the common factor in the finite-radius bound.
    def shell(y):
        return y**2.5*(3-2*y)*math.exp(-y)
    points = [(5-math.sqrt(10))/2,(5+math.sqrt(10))/2]
    minimum,maximum = shell(points[1]),shell(points[0])
    assert all(minimum<=shell(y)<=maximum for y in np.geomspace(1e-5,100,1000))
    from scipy.special import gamma, gammainc, gammaincc
    # Gaussian smearing with t=Q^2. Split the error at Qmax.
    s, qmax, delta, f0, mass = .6,3.,.01,1.,1.
    x = s*qmax*qmax
    bound = (delta*gammainc(2.5,x)+f0*gammaincc(2.5,x))*gamma(2.5)/(24*math.pi**2*mass*s**2.5)
    low = quad(lambda q:q**4*math.exp(-s*q*q),0,qmax)[0]
    high = quad(lambda q:q**4*math.exp(-s*q*q),qmax,np.inf)[0]
    assert abs(bound-(delta*low+f0*high)/(12*math.pi**2*mass))<1e-13
    return {"finite_radius_constants":[minimum,maximum],"smoothed_error_example":float(bound)}


if __name__ == "__main__":
    print(json.dumps({"rational":exact_example(),"continuous_band":smooth_example(),
                      "finite_resolution":resolution_control()},indent=2))
