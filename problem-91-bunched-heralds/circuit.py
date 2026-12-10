"""Write the first four columns of our unitary in the public submission format."""

import json
from math import isqrt, lcm
import sympy as s
from verify import make_circuit


def certificate():
    u = make_circuit()
    alpha = s.sqrt(2)+s.sqrt(3)
    def coefficients(expr):
        if expr == 0:
            return []
        return list(reversed(s.to_number_field(expr,alpha).coeffs()))
    matrix = [[[coefficients(s.re(u[i,j])),coefficients(s.im(u[i,j]))]
               for j in range(4)] for i in range(5)]
    denom = lcm(*(int(s.denom(c)) for row in matrix for entry in row for part in entry for c in part))
    rows = [[[[int(c*denom) for c in part] for part in entry] for entry in row] for row in matrix]
    bits = 96
    scale = 1<<bits
    low = isqrt(2*scale**2)+isqrt(3*scale**2)
    # The desired root is in [low,low+2] / scale. Its polynomial is increasing near it.
    def poly(x):
        return x**4-10*x*x*scale*scale+scale**4
    if poly(low+1)<0:
        low+=1
    assert poly(low)<0<poly(low+1)
    return {"polynomial":[1,0,-10,0,1],"interval":{"lower":low,"upper":low+1,"bits":bits},
            "denominator":denom,"matrix":rows}


if __name__=="__main__":
    print(json.dumps(certificate(),indent=2))
