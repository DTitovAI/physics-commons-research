"""Compare analytic derivatives with direct Taylor series from Marshall v1.0.1."""
from argparse import ArgumentParser
import json
from pathlib import Path
from random import Random
import sys

from flint import arb, arb_series, ctx

from check_chart_tape import ChartTest, CONTACTS
from check_tube import adjusted_transfer, area_derivatives, contact_bounds, dot


def agree(a, b):
    if not a.overlaps(b) or not (a-b).abs_upper() < arb('1e-48'):
        raise ArithmeticError(f'Disjoint or insufficiently resolved derivatives: {a}, {b}')


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    release = parser.parse_args().release.resolve()
    sys.path.insert(0, str(release/'src'))
    import f_arb
    import local_lemma_arb as geometry

    ctx.prec = 192
    test = ChartTest(release)
    own, mu, _ = adjusted_transfer(test, release)
    original = f_arb.FArb(release/'runs'/'f_w030.npy')
    original.c[9] += mu
    rng = Random(91263)
    area_checks = contact_checks = 0
    for index in (0, 3, 63, 256, 511, 720, 808, 1001, 1293, 1529):
        center = test.by_index[index][2]
        z = [v+arb(rng.randrange(-10, 11))/2**20 for v in center]
        jac = test.contacts(z, derivative=True)
        directions = [[int(i == j) for i in range(6)] for j in range(6)]
        directions += [[rng.randrange(-16, 17)/8 for _ in range(6)] for _ in range(4)]
        for direction in directions:
            velocity = list(map(arb, direction))
            series = [arb_series([a, b, arb(0)], prec=3) for a, b in zip(z, velocity)]
            centers, angles = geometry.state(series)
            area = original.b(series)
            gradient, hessian = area_derivatives(test, own, z, velocity)
            agree(dot(gradient, velocity), geometry.coef(area, 1))
            agree(hessian, 2*geometry.coef(area, 2))
            area_checks += 2
            _, second = contact_bounds(test, z, velocity)
            for row, curvature, contact in zip(jac, second, CONTACTS):
                reference = geometry.g(centers, angles, contact)
                agree(dot(row, velocity), geometry.coef(reference, 1))
                agree(curvature, 2*geometry.coef(reference, 2))
                contact_checks += 2
    print(json.dumps({'tested_centers': 10, 'directions_per_center': 10,
                      'area_transfer_derivative_crosschecks': area_checks,
                      'contact_derivative_crosschecks': contact_checks,
                      'all_intervals_overlap': True, 'absolute_difference_upper': '1e-48'}, indent=2))


if __name__ == '__main__':
    main()
