"""Diagnostics for metal.md, cuts.md and channels.md. Assumes NumPy.
Floating-point tests of identities and limiting regimes only.
No simulation of an infinite system or of the infimum over all cuts.
"""
from fractions import Fraction as F
import numpy as np
from numpy import pi, sin, cos, sqrt


def require(ok):
    if not ok:
        raise ArithmeticError("diagnostic failed")


def close(x, y, tol=1.e-8):
    require(np.allclose(x, y, rtol=tol, atol=tol))


def psi(y):
    return .5/np.cosh(.5*y)


def bracket(a, b, fun):
    for _ in range(65):
        z = .5*(a+b)
        mask = fun(z) < 0
        a, b = np.where(mask, z, a), np.where(mask, b, z)
    return .5*(a+b)


def grid(n):
    return (np.arange(n)+.5)*pi/n


def metal(t, W, n=1024, m=1024):
    # Integrate C1 in the angle, with the implicit Jacobian.
    u, p = grid(n), grid(m)
    h, c = sin(u), cos(u)
    s = bracket(0., 1., lambda v: v*(v*v/(1-v*v)+h*h)-(W/(2*t))**2)
    ds = -2*s*h*c/((3*s*s-s**4)/(1-s*s)**2+h*h)
    f = (1+s*s)/sqrt(1-s*s)
    df = s*(3-s*s)/(1-s*s)**1.5
    E = 2*t*f*c
    dE = (2*pi*t/n)*(f*h-df*ds*c)
    zeta = 2*t*(c+1j*s*h)/sqrt(1-s*s)
    G = 1/(zeta[:, None]+2*t*cos(p))
    A = -G.imag/pi
    j2 = (2*t*sin(p))**2
    rho, K = A.mean(axis=1), (A**2 @ j2)/m
    close(zeta+W**2*G.mean(axis=1), E)
    close(dE @ rho, 1.)
    close(dE @ A, 1.)
    close(K, 2*t*t*h*h/(pi*W)**2)
    require(np.all(dE > 0))
    gamma = sqrt(sqrt(4*t**4+W**4)-2*t*t)
    D0 = 2*t*t/gamma
    tests = []
    for b in (.05, .2, .5, 1., 2., 5., 10., 20., 40.):
        y, r = b*E, psi(b*E)
        v = (dE*r) @ A
        norm = (v*v) @ j2/m
        var = (r*r*dE) @ rho
        D = pi*((r*r*dE) @ K)/var
        V2 = norm/var
        require(D >= b*V2/pi-2e-10)
        # The heat vertex has (E+E')^2/4, including off-diagonal terms.
        v1 = (dE*r*E) @ A
        v2 = (dE*r*E*E) @ A
        heat = ((v*v2+v1*v1)/2) @ j2/m
        heat_var = (r*r*dE*E*E) @ rho
        heat_D = pi*((r*r*dE*E*E) @ K)/heat_var
        by_A = b*sqrt((2*(v*v2-v1*v1)) @ j2/m/norm)
        tests.append([pi*D/(b*V2), 1.5*pi*heat_D*heat_var/(b*heat),
                      D/D0, heat_D/D0, by_A/(pi*sqrt(2))])
    close(tests[-1], np.ones(5), .06)
    # A different calculation from the density resolvent at band centre.
    Q = 1.e-4
    P = 2*grid(16384)
    z = lambda p: 1/(1j*gamma+2*t*cos(p))
    B = (z(P+Q/2)*z(P-Q/2).conj()).mean()
    close(2*gamma*(1-W*W*B.real)/Q**2, D0, 2.e-6)
    return tests


def limiting_lanczos(d):
    # Integrate the rescaled difference law by discrete convolutions
    # rather than generating it from recurrence coefficients.
    step = .125
    x = step*np.arange(-2400, 2401)
    f = psi(x)
    if d == 0:
        w = np.convolve(f, f)
    else:
        w = (np.convolve(f*x*x, f)-np.convolve(f*x, f*x))/2
    w *= step*step
    close(w.sum(), pi**2 if d == 0 else pi**4/2)
    w /= w.sum()
    y = step*(np.arange(w.size)-w.size//2)
    close(w[w.size//2]/step, (1 if d == 0 else 2/3)/pi**2)
    old, p, a = np.zeros_like(w), np.ones_like(w), 0.
    for j in range(1, 17):
        q = y*p-a*old
        a = sqrt((q*q) @ w)
        close(a, pi*sqrt(j*(j+1+2*d)), 2.e-7)
        old, p = p, q/a


def rational_cuts():
    for d in (0, 1):
        w = F(1)
        for k in range(1, 1001):
            x, y = 2*k-1, 2*k
            r = 1/(w*x*(x+1+2*d))  # pi^2 r_{k-1}
            w *= F(x*(x+1+2*d), y*(y+1+2*d))
            if d == 0:
                require(w == F(1, y+1) and r == F(1, y) and r > w)
            else:
                require(w == F(3*(k+1), (y+1)*(y+3)))
                require(r == F(y+1, 6*k*(k+1)) and 9*r > 4*w)


def mixed(d, N, delta, n=1200, m=320):
    # Fixed b=2, t=1, W=3. Central energy window only in the
    # large-detuning run. Resolve the retarded branch at small eta.
    alpha, W = 1/(1+N), 3.
    E = (2*grid(n)/pi-1)*9
    p, j2 = grid(m), (2*sin(grid(m)))**2
    z = E+1.e-5j
    scale = W if d else W*sqrt(1-alpha)
    v = (z+sqrt(z-2*scale)*sqrt(z+2*scale))/2
    for _ in range(50):
        f, df = (1-alpha)/v, -(1-alpha)/v**2
        for shift in (delta, -delta):
            k = v-shift
            a = 1/(sqrt(k-2)*sqrt(k+2))
            f += .5*alpha*a
            df -= .5*alpha*k*a**3
        err = v-z+W*W*f
        if np.max(abs(err)) < 2.e-12:
            break
        step = err/(1+W*W*df)
        for _ in range(32):
            step = np.where(step.imag >= v.imag, step*.5, step)
        v -= step
        require(np.all(v.imag > 0))
    close(err, 0., 1.e-10)
    rho = -f.imag/pi
    r = psi(2*E)
    weight = E**(2*d)
    dx = 18/n
    var = dx*np.dot(weight*r*r, rho)
    mid = dc = 0.
    for shift in (delta, -delta):
        A = -(1/(v[:, None]-shift+2*cos(p))).imag/pi
        dc += pi*dx*np.dot(weight*r*r, (A*A) @ j2)/m
        v0 = dx*(r @ A)
        integrand = v0*v0
        if d:
            v1 = dx*((r*E) @ A)
            v2 = dx*((r*E*E) @ A)
            integrand = .5*(v1*v1+v2*v0)
        mid += np.dot(integrand, j2)/m
    return np.array([dc, mid])*(alpha/2)/var


def main():
    print("Numerical diagnostics only. NumPy", np.__version__)
    rational_cuts()
    for d in (0, 1):
        limiting_lanczos(d)
    print("2000 exact cut identities and gaps. 16 recurrence steps per limiting law.")
    print("Single band, t=1. W, min pi*D/(b*V^2), charge and heat D/D* at b=40")
    for W in (.7, 1., 1.8, 3.):
        tests = np.array(metal(1., W))
        print("%.1f %.6f %.6f %.6f" % (W, min(tests[:, 0]), *tests[-1, 2:4]))
    print("36 midpoint comparisons, 4 density-pole diagnostics and spectral sum rules.")
    for n in (1200, 2400):
        hot = [mixed(1, N, 0, n)*(N+1) for N in (63, 255, 1023)]
        cold = [mixed(0, 1, delta, n)*delta**4 for delta in (80, 160, 320)]
        for label, values in (("heat*(N+1)", hot), ("charge*Delta^4", cold)):
            # Check scale stability in two independent integrals.
            close(values[-1]/values[-2], 1., .012)
            print(n, label, "D,V^2", " ".join("(%.5f,%.5f)" % tuple(v) for v in values))
        if n == 2400:
            close(old/hot[-1], 1., .002)
            close(other/cold[-1], 1., .002)
        old, other = hot[-1], cold[-1]
    print("Mixed-orbital diagnostics at fixed b=2 are central-window quadratures.")


if __name__ == "__main__":
    main()
