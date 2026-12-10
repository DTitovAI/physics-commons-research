"""Build and check our rational realization of Eberhard's published two-setting family."""
from fractions import Fraction
from itertools import product
from pathlib import Path
import json


def encoded(x):
    x = Fraction(x)
    return x.numerator if x.denominator == 1 else str(x)


def make_witness():
    root_q = Fraction(1, 1000)
    q = root_q**2
    normal = 1 + q*q
    rho = {"diagonal": [encoded(1/normal), 0, 0, encoded(q*q/normal)],
           "upper": [[0, 0], [0, 0], [encoded(q/normal), 0], [0, 0], [0, 0], [0, 0]]}
    def settings(sign):
        return [[0, 1, 0, 0], [encoded(q/(1+q)), encoded(1/(1+q)),
                               encoded(sign*root_q/(1+q)), 0]]
    # The two negative singles in CH are read from the (0,0) setting pair.
    # Outcome 0 is the plus event, and a miss is one of its two alternatives.
    c = [[[[int(a == 0 and b == 0)*(1-2*int(x == y == 1))
            - int(x == y == 0)*(int(a == 0)+int(b == 0))
            for b in range(3)] for a in range(3)] for y in range(2)] for x in range(2)]
    assignments = list(product(range(3), repeat=2))
    local = max(sum(c[x][y][u[x]][v[y]] for x,y in product(range(2),repeat=2))
                for u,v in product(assignments,repeat=2))
    assert local == 0
    def gap(eta):
        return q*q/normal * (eta*eta*(1+2/(1+q))-2*eta)
    critical = 2*(1+q)/(3+q)
    target = Fraction(33,50)
    window = Fraction(2,3) + Fraction(1,10**6)
    assert gap(critical) == 0 and gap(target) < 0 < gap(window)
    witness = {"rho":rho, "alice":settings(1), "bob":settings(-1), "bell":c}
    return witness, {"critical_efficiency":str(critical), "target_gap":str(gap(target)),
                     "calibration_gap":str(gap(window)), "local_bound":local,
                     "local_assignments_checked":len(assignments)**2}


if __name__ == "__main__":
    witness, result = make_witness()
    dest = Path(__file__).resolve().parent/"submission"/"witness.json"
    dest.parent.mkdir(exist_ok=True)
    dest.write_text(json.dumps(witness,indent=2)+"\n")
    print(json.dumps(result,sort_keys=True))
