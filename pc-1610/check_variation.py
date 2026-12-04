"""Independent check of the three radial shape derivatives at the uniform ball."""
import json
from math import pi
import numpy as np
from numpy.polynomial.legendre import leggauss


def main():
    nodes, weights = leggauss(128)
    x, w = (1+nodes)/2, weights/2
    h = lambda r: r*r*(1-r)**2
    dh = lambda r: 2*r*(1-r)*(1-2*r)
    rho = 3/(2*pi)
    # On the half mass interval t=x^3 both paired radii are smooth functions of x.
    near, far = x/np.cbrt(2), np.cbrt(1-x**3/2)
    wt = 3*x*x*w

    def energies(eps):
        moved = x+eps*h(x)
        jacobian = (moved/x)**2*(1+eps*dh(x))
        H = sum(w * (2*x**3)*(6*x**2)/moved)
        W = sum(wt/(near+far+eps*(h(near)+h(far))))
        J = sum(w*4*pi*x*x*rho**(4/3)*jacobian**(-1/3))
        return np.array([H,W,J])

    analytic = np.array([
        -sum(w*(2*x**3)*6*h(x)),
        -sum(wt*(h(near)+h(far))/(near+far)**2),
        -sum(w*4*pi*x*x*rho**(4/3)*(dh(x)+2*h(x)/x))/3,
    ])
    eps = 2.0**-15
    finite_difference = (energies(eps)-energies(-eps))/(2*eps)
    assert abs(energies(0)[0]-2.4) < 1e-12
    assert max(abs(analytic-finite_difference)) < 2e-9
    print(json.dumps({"quantities":["H","W","J"],"analytic_derivatives":analytic.tolist(),
                      "centered_finite_differences":finite_difference.tolist(),
                      "max_absolute_difference":float(max(abs(analytic-finite_difference)))}, indent=2))


if __name__ == "__main__":
    main()
