"""Exact boundary checks, an independent angular integral and a redshift example."""

from fractions import Fraction as F
from itertools import product
from math import cos, pi, sin, sqrt
from pathlib import Path
import runpy

import numpy as np
import sympy as sp

api = runpy.run_path(str(Path(__file__).with_name("closure.py")))
contains, reconstruct, moments = (api[k] for k in ("contains", "reconstruct", "moments"))


def cap_input(v, e, h):
    # Direct integration of (1,ell)(1+v.ell) about the axis e.
    t = 1-2*h
    a1 = (1-t**2)/4
    a2 = (1-t**3)/6
    transverse = (h-a2)/2
    parallel = sum(x*y for x, y in zip(v, e))
    m = h + a1*parallel
    j = tuple(a1*x+a2*parallel*x+transverse*(y-parallel*x) for x, y in zip(e, v))
    return m, j


def integrate(axis, cut, f):
    """Independent Gauss/azimuth quadrature in coordinates aligned to a test axis."""
    axis = np.asarray(axis, dtype=float)
    axis /= np.linalg.norm(axis)
    tangent = np.eye(3)[np.argmin(np.abs(axis))]
    tangent = tangent - np.dot(tangent, axis)*axis
    tangent /= np.linalg.norm(tangent)
    other = np.cross(axis, tangent)
    nodes, weights = np.polynomial.legendre.leggauss(6)
    out = [np.zeros((3,)*k) for k in range(4)]
    for lo, hi in ((-1., cut), (cut, 1.)):
        for node, weight in zip(nodes, weights):
            z = (lo+hi+(hi-lo)*node)/2
            for az in range(16):
                phi = 2*pi*az/16
                ell = z*axis + sqrt(1-z*z)*(cos(phi)*tangent+sin(phi)*other)
                mass = weight*(hi-lo)/64*f(ell)
                # dOmega/(4*pi) = dz/2 times the normalized azimuthal measure.
                out[0] += mass
                out[1] += mass*ell
                out[2] += mass*np.outer(ell, ell)
                out[3] += mass*np.einsum("i,j,k->ijk", ell, ell, ell)
    return out


def azimuthal_witness(k, sign):
    """Integrate over occupied sectors, splitting at every jump in the azimuth."""
    zeros = [pi*(i+0.5)/k for i in range(2*k)]
    edges = [0., *zeros, 2*pi]
    nodes, wg = np.polynomial.legendre.leggauss(18)
    total = [np.zeros((3,)*n) for n in range(4)]
    for lo, hi in zip(edges, edges[1:]):
        if sign*cos(k*(lo+hi)/2) < 0:
            continue
        for tx, tw in zip(nodes, wg):
            theta = pi*(1+tx)/2
            for px, pw in zip(nodes, wg):
                phi = (lo+hi+(hi-lo)*px)/2
                n = np.array([sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta)])
                weight = tw*pw*(hi-lo)*sin(theta)/16
                total[0] += weight
                total[1] += weight*n
                total[2] += weight*np.outer(n, n)
                total[3] += weight*np.einsum("i,j,k->ijk", n, n, n)
    return total


def main():
    v = (F(3, 5), 0, 0)
    zero = (0, 0, 0)
    assert contains(0, zero, v) and contains(1, (F(1, 5), 0, 0), v)
    assert not contains(0, (0, 0, F(1, 10000)), v)
    assert not contains(1, zero, v)
    # Endpoint, even and odd roots test the exact sign routine independently.
    h = api["H"]
    for expr, yes in ((h*(1-h)*(3*h-1)**2, True), (-h*(1-h), False),
                      ((h-F(1, 4))*(h-F(1, 3)), False), (0, True),
                      (h-1, False), ((1-h)**3, True)):
        assert api["nonnegative"](sp.Poly(expr, h, domain=sp.QQ)) == yes
    assert not contains(F(1, 2), (F(1, 10), 0, F(3, 10)), v)
    for m, jz in product((F(1, 10), F(1, 2), F(4, 5)), (F(1, 10), F(1, 4), F(2, 5))):
        assert contains(m, (0, 0, jz), zero) == (jz <= m*(1-m))

    axes = ((F(3, 5), F(4, 5), 0), (0, 0, 1), (F(-4, 5), 0, F(3, 5)))
    boosts = (v, (F(2, 3), F(-1, 3), F(1, 3)), (0, 0, F(99, 100)))
    cases = 0
    for velocity, axis, area in product(boosts, axes, (F(1, 19), F(1, 3), F(1, 2), F(31, 32))):
        mass, flux = cap_input(velocity, axis, area)
        center = tuple(mass*x/3 for x in velocity)
        inner = tuple((x+2*y)/3 for x, y in zip(center, flux))
        outer = tuple(x+F(1, 10**9)*y for x, y in zip(flux, axis))
        assert contains(mass, flux, velocity) and contains(mass, inner, velocity)
        assert not contains(mass, outer, velocity)
        complement = tuple(F(y, 3)-x for x, y in zip(flux, velocity))
        assert contains(1-mass, complement, velocity)
        cases += 1
    print(f"{cases} exact cap boundaries, interior mixtures, particle-hole twins and exterior perturbations")

    axis = axes[0]
    mass, flux = cap_input(v, axis, F(1, 3))
    center = tuple(mass*x/3 for x in v)
    inner = tuple((x+2*y)/3 for x, y in zip(center, flux))
    rec = reconstruct(mass, inner, v)
    assert rec["scaling"][0] <= F(3, 2) <= rec["scaling"][1]
    direct_axis = np.array([float(x) for x in axis])
    direct = integrate(direct_axis, 1/3, lambda ell:
                       float(mass)/3 + (2/3)*(float(ell @ direct_axis) >= 1/3))
    got = moments(rec)
    err = max(float(np.max(np.abs(a-b))) for a,b in zip(direct, got))
    assert err < 1e-9
    vnum = np.array(v, dtype=float)
    assert abs(direct[0]+vnum@direct[1]-float(mass)) < 2e-14
    assert np.max(np.abs(direct[1]+direct[2]@vnum-np.array(inner, dtype=float))) < 2e-14
    print(f"tilted interior mixture: ranks 0 through 3 versus direct angular integration, max error {err:.3g}")

    dipole = integrate((0, 0, 1), 0., lambda ell: 0.5+3*ell[2]/8)
    reconstructed = moments(reconstruct(F(1, 2), (F(1, 10), 0, F(1, 8)), v))
    assert np.allclose(dipole[2], reconstructed[2], atol=1e-12, rtol=0)
    assert abs(dipole[3][2,2,2]-3/40) < 1e-13
    assert abs(reconstructed[3][2,2,2]-1/16) < 1e-12
    assert abs((dipole[3]-reconstructed[3])[2,2,2]-1/80) < 1e-12
    print("smooth dipole: pressure agrees, true Qzzz=3/40, closure Qzzz=1/16, absolute error=1/80")

    for k, extremum in ((2, 2/(3*pi)), (3, 3/16)):
        for sign in (-1, 1):
            density, flow, pressure, third = azimuthal_witness(k, sign)
            for speed in (0., .6, .99):
                velocity = np.array([0., 0., speed])
                assert abs(density+velocity@flow-.5) < 2e-13
                assert np.max(np.abs(flow+pressure@velocity-velocity/6)) < 2e-13
            observed = pressure[0,0]-pressure[1,1]
            if k == 3:
                assert np.max(np.abs(pressure-np.eye(3)/6)) < 2e-13
                observed = third[0,0,0]-3*third[0,1,1]
            assert abs(observed-sign*extremum) < 2e-13
    print("opposite azimuthal witnesses: sharp half-widths 2/(3*pi) and 3/16, at three boosts")

    redshift = F(3, 2)
    edges = (1, 2, 3)
    lo, hi = redshift*1, redshift*2
    weights = [max(0, min(hi, b)**3-max(lo, a)**3)/(hi**3-lo**3)
               for a, b in zip(edges, edges[1:])]
    assert sum(weights) == 1 and weights[0] == F(37, 189)
    print("FLRW two-bin overlap, occupied and empty weights:", *weights)


if __name__ == "__main__":
    main()
