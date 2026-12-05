"""Replace three baseline Gram forms by their sharp rational circular-coordinate squares."""
import argparse
import json
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path


def gram(n, terms):
    basis = list(product((0,1),repeat=n-1))
    matrix = [[Q(0) for _ in basis] for _ in basis]
    for k,weight in terms:
        coeff = []
        for exponents in basis:
            indices = [i+1 for i,v in enumerate(exponents) if v]
            power = len(indices)
            total = sum((-1)**sum(j not in subset for j in indices)
                        for subset in combinations(range(n),k))
            coeff.append((total*(1,0,-1,0)[power%4], total*(0,1,0,-1)[power%4]))
        for i,(r,s) in enumerate(coeff):
            for j,(u,v) in enumerate(coeff):
                matrix[i][j] += weight*(r*u+s*v)
    return [[str(z) for z in row] for row in matrix]


def build(source):
    base = json.loads(Path(source).read_text())
    sharp = {"A4": (4,Q(3,2),[(1,Q(9,8)),(2,Q(1,8))]),
             "D5-": (5,Q(15,2),[(1,Q(3,2)),(2,Q(3,4))]),
             "F20_0": (5,Q(25,4),[(1,Q(5,4)),(2,Q(5,8))])}
    for row in base["proofs"]:
        if row["case"] in sharp:
            n,margin,terms = sharp[row["case"]]
            row.update(margin=str(margin),gram=gram(n,terms))
    return base


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("input", help="own baseline proof.json")
    parser.add_argument("output", help="destination directory")
    args=parser.parse_args()
    out=Path(args.output)
    out.mkdir(parents=True,exist_ok=True)
    (out/"proof.json").write_text(json.dumps(build(args.input),indent=1)+"\n")
