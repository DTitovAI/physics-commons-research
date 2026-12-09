"""Certify the two-electron H- input using Hill's unique subthreshold eigenvalue."""
from fractions import Fraction as F
from pathlib import Path
import json
from helium import WEDGE, action, add, integral, multiply, singular, terms, upper

def lower_bound():
    case = json.loads(Path(__file__).with_name("hydride.json").read_text())
    b = F(case["rate"])
    target = F(case["L"])
    edge = F(-1,2)
    basis = terms(case["degree"])
    assert len(basis) == len(case["coefficients"]) and b > 0 and target < edge
    p = {k:F(c,case["den"]) for k,c in zip(basis,case["coefficients"])}
    # After x=b*r the kinetic, nuclear and pair terms scale as b^2, b and b.
    free, pair = action(p)
    middle = (target+edge)/2
    residual = {}
    add(residual,free,b*b)
    add(residual,multiply(WEDGE,p),-b*b-middle)
    add(residual,multiply({(1,0,1):4},p),b*b-b)
    add(residual,pair,b)
    norm = integral(multiply(WEDGE,multiply(p,p)))
    assert norm > 0
    squared = upper(singular(multiply(residual,residual)))/norm
    assert 0 <= squared < ((edge-target)/2)**2
    return target

if __name__ == "__main__":
    print("H- spectral lower bound",lower_bound(),"hartree, using Hill's theorem.")
