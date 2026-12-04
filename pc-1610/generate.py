"""Build the two-electron radial shell witness. Prints shells.json to stdout."""
import argparse
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid


def integral_from_left(values, radii):
    return cumulative_trapezoid(values, radii, initial=0.0)


def integral_from_right(values, radii):
    return -integral_from_left(values[::-1], radii[::-1])[::-1]


def solve_profile():
    radii = np.linspace(0, 1, 32769)
    shape = (1-radii*radii)**2
    for _ in range(500):
        radial_mass = radii*radii*shape**3
        inside = integral_from_left(radial_mass, radii)
        outside = integral_from_right(radial_mass, radii)
        factor = 2/inside[-1]
        inside *= factor
        outside *= factor
        # Invert a small tail mass directly to retain precision near both edges.
        partner = np.where(inside < 1, np.interp(inside, outside[::-1], radii[::-1]),
                           np.interp(outside, inside, radii))
        electric = np.divide(inside, radii*radii, out=np.zeros_like(radii), where=radii > 0)
        drift = electric - 1/(radii+partner)**2
        proposed = integral_from_right(drift, radii)
        proposed = np.maximum(0, proposed/proposed.max())
        error = max(abs(proposed-shape))
        shape = 0.55*shape + 0.45*proposed
        if error < 1e-13:
            break
    else:
        raise RuntimeError("Radial iteration failed to settle")
    radial_mass = radii*radii*shape**3
    radial_mass *= 2/trapezoid(radial_mass, radii)
    return radii, shape, integral_from_left(radial_mass, radii), drift


def shell_rows(count, uniform):
    radii, shape, mass, drift = solve_profile()
    monitor = np.ones_like(radii) if uniform else np.maximum((radii*shape*abs(drift))**(2/3), 1e-3)
    coordinate = integral_from_left(monitor, radii)
    edges = np.interp(np.linspace(0, coordinate[-1], count+1), coordinate, radii)
    ticks = 10**12
    edge_ticks = np.rint(edges*ticks).astype(np.int64)
    mass_ticks = np.rint(np.interp(edge_ticks/ticks, radii, mass)*ticks).astype(np.int64)
    mass_ticks[0], mass_ticks[-1] = 0, 2*ticks
    return np.column_stack([edge_ticks[1:], np.diff(mass_ticks)]).tolist()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shells", type=int, default=1024, choices=range(1,1025), metavar="N")
    parser.add_argument("--uniform", action="store_true")
    args = parser.parse_args()
    print(json.dumps({"shells": shell_rows(args.shells, args.uniform)}))
