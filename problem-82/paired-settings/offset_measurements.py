"""Eight different settings on each arm without the Schmidt-axis/Eberhard pair."""
from fractions import Fraction as F
from itertools import product
import argparse
import json
import numpy as np
from certificate import norm, quantum, scaled
from critical_interval import pair_tables
from face_solver import exact_on_face
from search import local_test


def settings(q, seed, count):
    rng = np.random.default_rng(seed)
    def analyzers():
        slopes = []
        while len(slopes) < count:
            z = tuple(F(int(k),5) for k in rng.integers(-9,10,2))
            if F(1,5) <= norm(z) <= 4 and z not in slopes:
                slopes.append(z)
        return slopes
    left,right = analyzers(),analyzers()
    def arm(own,remote):
        entries = list(own)
        options = [(k,s) for k in range(count) for s in (1,-1)]
        rng.shuffle(options)
        # Give every opposite analyzer a herald before spending the remaining settings.
        seen = set()
        primary,other = [],[]
        for k,sign in options:
            (other if k in seen else primary).append((k,sign))
            seen.add(k)
        for k,sign in (primary+other)[:8-count]:
            x,y = remote[k]
            entries.append(scaled(q if sign>0 else -q/norm((x,y)),(x,-y)))
        assert len(set(entries)) == len(entries) == 8 and all(norm(z) for z in entries)
        # Put the rare inputs first to select the restricted LP strategies efficiently.
        return entries[count:]+entries[:count]
    return arm(left,right),arm(right,left)


def check(q, seed, count):
    a,b = settings(q,seed,count)
    eta = F(33,50)
    pairs = [[quantum(q,z,w,eta) for w in b] for z in a]
    moments = [F(1)]
    moments += [sum(pairs[x][0][k]) for x in range(8) for k in (0,2)]
    for y in range(8):
        for j in (0,2):
            moments.append(sum(row[j] for row in pairs[0][y]))
            moments.extend(pairs[x][y][i][j] for x in range(8) for i in (0,2))
    assert pair_tables(moments) == pairs
    models = exact_on_face(pairs,moments)
    result = {"q":str(q),"seed":seed,"regular_settings_per_arm":count,"settings":"8x8"}
    if models:
        return {**result,"outcome":"exact_local","strategies":len(models),"checked_cells":576}
    cast = lambda zs: [complex(float(x),float(y)) for x,y in zs]
    return {**result,**local_test(float(q),cast(a),cast(b),float(eta))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("count",type=int,choices=[3,4])
    parser.add_argument("--seeds",nargs="+",type=int,default=[136,277])
    args = parser.parse_args()
    for q,seed in product([F(1,64),F(1,8),F(2,5)],args.seeds):
        print(json.dumps(check(q,seed,args.count)),flush=True)
