"""Replay the separated 68.5% control with rational inputs and an integer Bell test."""
import itertools
import json
import sys
from fractions import Fraction as F
from pathlib import Path
from certificate import quantum


def enc(v):
    return v.numerator if v.denominator == 1 else str(v)


def control(destination,secondary=False):
    captures = Path(__file__).with_name("search-2-8300.jsonl").read_text().splitlines()
    record = next(r for r in map(json.loads, captures) if r["locality"] == "candidate")
    dual = record["dual"]
    scale = max(map(abs, dual))
    coeff = [round(v/scale) for v in dual]
    assert all(abs(v/scale-k) < 1.e-8 for v, k in zip(dual, coeff))
    include = {0:0, 2:1}
    def term(x, y, a, b):
        i = 1+2*x+include[a] if a in include else None
        j = 1+2*y+include[b] if b in include else None
        return (int(x == y == 0)*coeff[0]
                + (coeff[i] if y == 0 and i is not None else 0)
                + (coeff[5*j] if x == 0 and j is not None else 0)
                + (coeff[5*j+i] if i is not None and j is not None else 0))
    bell = [[[[term(x,y,a,b) for b in range(3)] for a in range(3)]
             for y in range(2)] for x in range(2)]
    strings = list(itertools.product(range(3), repeat=2))
    classical = max(sum(bell[x][y][a[x]][b[y]] for x,y in itertools.product(range(2),repeat=2))
                    for a,b in itertools.product(strings, repeat=2))
    if secondary:
        q = F(1,4)
        states = [(F(0),F(0)),(F(1),F(0))]
        opposite = [(q,F(0)),(-q,F(0))]
        contrast_eta = F(767,1000)
    else:
        q = F(1,40)
        h = F(31623,200000)
        states = [(F(0),F(0)), (h,F(0))]
        opposite = [(F(0),F(0)), (-h,F(0))]
        contrast_eta = F(137,200)
    def gap(eta):
        return sum(sum(bell[x][y][a][b]*v for a,row in enumerate(quantum(q,z,w,eta))
                       for b,v in enumerate(row)) for x,z in enumerate(states)
                   for y,w in enumerate(opposite)) - classical
    def effects(slopes):
        return [[enc(t*t/(1+t*t)), enc(1/(1+t*t)), enc(t/(1+t*t)), 0] for t,_ in slopes]
    state = {"diagonal":[enc(1/(1+q*q)), 0, 0, enc(q*q/(1+q*q))],
             "upper":[[0,0],[0,0],[enc(q/(1+q*q)),0],[0,0],[0,0],[0,0]]}
    spec = {"rho":state,"alice":effects(states),"bob":effects(opposite),"bell":bell}
    destination.mkdir(parents=True, exist_ok=True)
    (destination/"witness.json").write_text(json.dumps(spec)+"\n")
    target = gap(F(33,50))
    contrast = gap(contrast_eta)
    assert classical == 0 and target < 0 < contrast
    if secondary:
        expected = lambda e:e*q*q*(4*e-(3+q*q))/(1+q*q)**2
        assert contrast == expected(contrast_eta) and target == expected(F(33,50))
    return {"local_bound":classical,"rational_gap_at_66_percent":str(target),
            "higher_efficiency":str(contrast_eta),"rational_gap_at_higher_efficiency":str(contrast),
            "control_on_81_local_assignments":True}


if __name__ == "__main__":
    print(json.dumps(control(Path(sys.argv[1]),"--secondary" in sys.argv[2:]),indent=2))
