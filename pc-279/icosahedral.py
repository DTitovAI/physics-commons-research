"""Exact threshold on a fixed noncentered quartet of icosahedral axes."""
from collections import defaultdict
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy

four = runpy.run_path(str(Path(__file__).parent/'four_settings.py'))
RAYS = four['RAYS']
# G = I + H/sqrt(5) in the order of the four unit vectors in the note.
H = ((0,-1,1,-1),(-1,0,1,-1),(1,1,0,-1),(-1,-1,-1,0))
SCALE = 10**10


def sqrt_interval(q):
    floor = isqrt((q.numerator*SCALE**2)//q.denominator)
    return F(floor,SCALE), F(floor+1,SCALE)


def key(r):
    k = sum(a*a for a in r)
    c = sum(r[i]*H[i][j]*r[j] for i in range(4) for j in range(4))
    return k,c


def norm_interval(key):
    k,c = key
    lo,hi = sqrt_interval(F(1,5))
    a,b = sorted((k+c*lo,k+c*hi))
    return sqrt_interval(a)[0],sqrt_interval(b)[1]


if __name__ == '__main__':
    winners = {(2,-2): F(1,2), (4,4): F(1,6), (4,8): F(1,6)}
    norm = {key(r):norm_interval(key(r)) for r in RAYS}
    threshold = sum(w*norm[k][0] for k,w in winners.items())
    upper = sum(w*norm[k][1] for k,w in winners.items())
    pairs_upper = (norm[(2,-2)][1]+norm[(2,2)][1])/2
    assert threshold > pairs_upper
    seed = [7,8,10,13,18]
    assert max(sum(row[i] for i in seed) for row in four['COEFF'])==6
    explicit = defaultdict(F)
    for i in seed:
        explicit[key(RAYS[i])] += F(1,6)
    assert explicit == winners
    base,_,_ = four['enumerate_vertices']()
    vertices = {tuple(sorted((image[i],w) for i,w in v))
                for v in base for image in four['ACTION']}
    count = 0
    next_upper = F(0)
    for vertex in vertices:
        coefficients = defaultdict(F)
        for i,w in vertex:
            coefficients[key(RAYS[i])] += w
        if coefficients==winners:
            count += 1
        else:
            rival = sum(w*norm[k][1] for k,w in coefficients.items())
            assert rival < threshold
            next_upper = max(next_upper,rival)
    assert len(vertices)==987 and count==2
    print(f'{len(vertices)} labeled vertices, {count} attain the exact expression.')
    print(f'Optimal ratio between {float(threshold):.10f} and {float(upper):.10f} (rounded).')
    print(f'Every other vertex is below {float(next_upper)+1e-8:.8f}.')
    print(f'Best fixed-pair CHSH {float(pairs_upper):.9f} (rounded), full threshold v about {float(1/threshold):.9f}.')
