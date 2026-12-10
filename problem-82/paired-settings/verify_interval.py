"""Independent interval replay. Requires only the Python standard library."""
import argparse
from fractions import Fraction as F
from functools import reduce
import gzip
from itertools import product
import json
from math import comb, prod
from pathlib import Path
from certificate import quantum

HERE = Path(__file__).resolve().parent


def directions(h,case):
    axes = ((F(1),F(0)),(F(0),F(1)))
    if case == "xy":
        alice,bob = axes,axes
    elif case == "complex":
        alice = ((F(3,4),F(1,4)),(F(-1,2),F(5,4)))
        bob = ((F(2,3),F(-1,3)),(F(1,5),F(1)))
    else:
        raise ValueError(case)
    def arm(local, remote, sign):
        records = [(F(0),F(0)),(sign*h,F(0))]
        for re,im in remote:
            radius = re*re+im*im
            records.extend([(h*h*re,-h*h*im),(-h*h*re/radius,h*h*im/radius)])
        return records+list(local)
    return arm(alice,bob,1),arm(bob,alice,-1)


def multiply(a,b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def load_control(path):
    with gzip.open(path,"rt") as f:
        rows = json.load(f)
    cells = [F(0)]*(8*8*9)
    total = F(0)
    for aa,bb,rat in rows:
        weight = F(rat)
        assert weight>0 and len(aa)==len(bb)==8 and all(d in "012" for d in aa+bb)
        total += weight
        for x,a in enumerate(map(int,aa)):
            for y,b in enumerate(map(int,bb)):
                cells[(x*8+y)*9+a*3+b] += weight
    assert total == 1
    return cells,len(rows)


def verify(case,low,high,efficiency="ch"):
    assert 0 <= low < high <= 1
    tag = "-".join(str(x).replace("/","_") for x in (case,low,high))
    suffix = {"ch":"","target":"-66","twothirds":"-2_3"}[efficiency]
    rate = {"target":F(33,50),"twothirds":F(2,3)}.get(efficiency)
    folder = HERE/f"bernstein-{tag}{suffix}"
    # A positive shared denominator for the complete nine-cell table.
    # Constants from the two static analyzers on each arm cancel in every identity.
    polys = [[1,0,0,0,1],[3,0,1],[3,0,1],[1,0,1],[1,0,1]]
    for arm in directions(F(1),case):
        distinct = {x*x+y*y for x,y in arm[2:6]}
        polys += [[1,0,0,0,r] for r in sorted(distinct)]
    coefficients = reduce(multiply,polys,[1])
    degree = len(coefficients)-1
    # Translate the mass polynomial to t=(h-low)/(high-low), then to Bernstein form.
    mass_power = [(high-low)**r*sum(coefficients[j]*comb(j,r)*low**(j-r)
                                    for j in range(r,degree+1)) for r in range(degree+1)]
    mass = [sum(mass_power[r]*F(comb(k,r),comb(degree,r)) for r in range(k+1))
            for k in range(degree+1)]
    assert min(mass)>0
    controls = []
    counts = []
    shared = folder/"prefix.json"
    prefix = json.loads(shared.read_text()) if shared.exists() else None
    if prefix:
        source_high = F(prefix["source_high"])
        assert low == 0 and high < source_high <= 1
        ratio = high/source_high
        label = "-".join(str(x).replace("/","_") for x in (case,low,source_high))
        source = HERE/f"bernstein-{label}{suffix}"
        source_mass = [sum(F(comb(k,j),comb(degree,j))*source_high**j*coefficients[j]
                           for j in range(k+1)) for k in range(degree+1)]
        source_controls = []
    for k in range(degree+1):
        if prefix and k<=prefix["last_index"]:
            point,count = load_control(source/f"point-{k:02}.json.gz")
            source_controls.append(point)
            weights = [source_mass[i]*comb(k,i)*ratio**i*(1-ratio)**(k-i)/mass[k]
                       for i in range(k+1)]
            assert min(weights) >= 0 and sum(weights)==1
            cells = [sum(w*table[j] for w,table in zip(weights,source_controls))
                     for j in range(576)]
        else:
            cells,count = load_control(folder/f"point-{k:02}.json.gz")
        counts.append(count)
        controls.append(cells)
    # On degree+1 different points compare against the four direct complex Born amplitudes.
    # Clearing D(h), both sides are polynomials of degree at most degree.
    for i in range(degree+1):
        t = F(i,degree)
        h = low+(high-low)*t
        eta = rate if rate is not None else 2*(1+h*h)/(3+h*h)
        den = sum(v*h**j for j,v in enumerate(coefficients))
        mixing = [mass[k]*comb(degree,k)*t**k*(1-t)**(degree-k)/den
                  for k in range(degree+1)]
        assert all(p>=0 for p in mixing) and sum(mixing) == 1
        aa,bb = directions(h,case)
        for x,y in product(range(8),repeat=2):
            cells = quantum(h*h,aa[x],bb[y],eta)
            for a,b in product(range(3),repeat=2):
                index = (x*8+y)*9+a*3+b
                reproduced = sum(v*row[index] for v,row in zip(mixing,controls) if v)
                assert cells[a][b] == reproduced
    return dict(geometry=case,h_interval=[str(low),str(high)],q_interval=[str(low**2),str(high**2)],
                denominator_degree=degree,exact_local_controls=len(controls),
                deterministic_records=sum(counts),settings="8x8",exact_probability_identities=576,
                exact_evaluations=576*(degree+1),efficiency=efficiency,
                endpoint_efficiency=str(rate if rate is not None else 2*(1+high*high)/(3+high*high)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case",choices=["xy","complex"])
    parser.add_argument("high",type=F)
    parser.add_argument("--low",type=F,default=F(0))
    parser.add_argument("--efficiency",choices=["ch","target","twothirds"],default="ch")
    args=parser.parse_args()
    print(json.dumps(verify(args.case,args.low,args.high,args.efficiency),indent=2))
