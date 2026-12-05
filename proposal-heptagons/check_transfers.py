"""Check the edge-transfer budget and floating-point margins for the deposited D5 table."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


HASHES = {
    'runs/D5_nodes.npy': '87d669a7419b037b801f753c173da484833a49ab2e00726375a8448d6ff1c020',
    'runs/D5_bins.json': 'afa2c4ac0d7330f73feb17f0cb16cb6426a7b6889ceef306db626ace6fbd9b85',
    'runs/f_w030.npy': 'ced5a7aa9466085f72fb20ffe698897925a71f1d6666e5c24b77d383ff2da1df',
    'src/bnb2.py': '9f4fb62823165b03a002d874285c43d3313c305f41bc8b739c3c07ae73bba9b4',
    'src/rig.py': '1ad0261beb059ca81f69fddca96199bfd8148dd808836fff676c6a825baecc9f',
}


def binary(x):
    return Fraction.from_float(float(x))


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def bilinear(nodes, t, s):
    a, b, c, d = map(binary, nodes)
    return (1-t)*(1-s)*a + t*(1-s)*b + (1-t)*s*c + t*s*d


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument('release', type=Path)
    root = p.parse_args().release.resolve()
    for name, expected in HASHES.items():
        require(sha256((root/name).read_bytes()).hexdigest()==expected, name)
    b = json.loads((root/'runs/D5_bins.json').read_text())
    nodes = np.load(root/'runs/D5_nodes.npy', allow_pickle=False)
    coef = np.load(root/'runs/f_w030.npy', allow_pickle=False)
    rb, cb = [list(map(binary, b[key])) for key in ('rb','cb')]
    require(nodes.shape==(len(rb),len(cb))==(30,21), 'table shape')
    require(rb[-1]==4 and cb[0]==-1 and cb[-1]==0 and
            rb[0] == binary(b['RTH']), 'domain endpoints')
    require(min(min(y-x for x,y in zip(z,z[1:])) for z in (rb,cb))>Fraction(1,25),
            'minimum cell width')
    require(np.all(nodes[0,:]==0) and np.all(nodes[:,-1]==0), 'continuity at the extension')
    require(all(0<=binary(v)<Fraction(2335,10000) for v in nodes.flat), 'node range')
    transfer = 4*(sum(abs(binary(x)) for x in coef)+Fraction(12,10**13))
    require(transfer<Fraction(2436,10000), 'edge transfer including the stationarity correction')

    # An absolute error e suffices for each binary64 operation of magnitude <= 4.
    # For an intersecting cell the numerator of a normalized endpoint is in [0,h].
    e = Fraction(1,2**51)
    coord_error = 2*e/(Fraction(1,25)-e)+e
    require(coord_error<52*e, 'normalized endpoint error')
    # The exact table is 1/4-Lipschitz in each normalized variable.
    # At fixed computed variables each (1-t), (1-s) has error <=e.
    # Their product has error <=3e+e^2; multiplication by a node adds at most e.
    # Four terms and three additions are bounded by 16e. See README.
    interpolation_error = coord_error/2+16*e
    require(interpolation_error < 42*e, 'bilinear rounding error')
    require(binary(1e-12)-interpolation_error-5*e > Fraction(9,10**13),
            'remaining one-sided outward margin')

    # Exercise both the analytic bound and the actual pinned four-corner routine.
    sys.path.insert(0,str(root/'src'))
    import bnb2
    table = bnb2.ObtTable4(root/'runs/D5_nodes.npy', root/'runs/D5_bins.json')
    rects, expected = [], []
    for i, (a,bx) in enumerate(zip(rb,rb[1:])):
        for j, (c,d) in enumerate(zip(cb,cb[1:])):
            near, far = [binary(v) for v in ((3*a+bx)/4,(a+3*bx)/4)]
            low, high = [binary(v) for v in ((3*c+d)/4,(c+3*d)/4)]
            rects.append(tuple(map(float,(near,far,low,high))))
            corner_nodes = (nodes[i,j],nodes[i+1,j],nodes[i,j+1],nodes[i+1,j+1])
            values = [bilinear(corner_nodes,(u-a)/(bx-a),(v-c)/(d-c))
                      for u in (near,far) for v in (low,high)]
            expected.append((min(values),max(values)))
    coords = np.array(rects).T
    bottom = table._rect(*coords,False)
    top = table._rect(*coords,True)
    error = max(max(abs(binary(x)-a),abs(binary(y)-b))
                for x,y,(a,b) in zip(bottom,top,expected))
    require(error<interpolation_error, 'deposited rectangle interpolation')
    print(json.dumps({'node_shape':list(nodes.shape), 'cells':len(expected),
                      'strict_min_cell_width':'1/25','edge_transfer_abs_bound':'0.2436',
                      'nonnegative_obtuse_transfer_bound':'0.2335','boundary_cost_bound':'0.4771',
                      'coordinate_error_less_than':'52/2^51',
                      'bilinear_corner_error_less_than':'42/2^51',
                      'outward_margin_after_remaining_additions_greater_than':'9e-13',
                      'exact_rectangle_comparisons':2*len(expected),
                      'largest_observed_error_as_exact_rational':str(error)},indent=2))


if __name__ == '__main__':
    main()
