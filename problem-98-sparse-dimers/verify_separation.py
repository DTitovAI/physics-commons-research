"""Compute two-spin Rayleigh quotients of an integer MPS, with no optimizer."""
from fractions import Fraction
import json
import gzip
from itertools import product
from pathlib import Path
from flint import fmpz_mat
from column_state import column_energies


def tile_bonds(width, height, origin):
    sites = [(origin[0]+x, origin[1]+y) for y in range(height) for x in range(width)]
    index = {point:i for i,point in enumerate(sites)}
    dimers, plane = [], []
    for i,(x,y) in enumerate(sites):
        for p in ((x+1,y),(x,y+1)):
            if p in index:
                plane.append((i,index[p]))
        if x%2 == 0:
            other = (x+(1 if y%2 == 0 else -1),y+1)
            if other in index:
                dimers.append((i,index[other]))
    return dimers,plane


def contract(tensors,bonds):
    A=[[fmpz_mat(x) for x in site] for site in tensors]
    AT=[[x.transpose() for x in site] for site in A]
    one=fmpz_mat([[1]])
    n=len(A)
    def forward(i,x):
        return AT[i][0]*x*A[i][0]+AT[i][1]*x*A[i][1]
    def insert(i,x,op):
        if op=='+':
            return AT[i][0]*x*A[i][1]
        if op=='-':
            return AT[i][1]*x*A[i][0]
        return AT[i][0]*x*A[i][0]-AT[i][1]*x*A[i][1]
    left=[one]
    for i in range(n):
        left.append(forward(i,left[-1]))
    right=[None]*n+[one]
    for i in reversed(range(n)):
        right[i]=A[i][0]*right[i+1]*AT[i][0]+A[i][1]*right[i+1]*AT[i][1]
    norm=int(left[-1][0,0])
    assert norm==int(right[0][0,0]) and norm>0
    sums=[]
    for family in bonds:
        total=0
        for x,y in family:
            i,j=sorted((x,y))
            def two(a,b):
                m=insert(i,left[i],a)
                for k in range(i+1,j):
                    m=forward(k,m)
                m=insert(j,m,b)
                return sum(int(u*v) for u,v in zip(m.entries(),right[j+1].entries()))
            # The mixed orientations have equal expectations for real tensors.
            total+=two('z','z')+4*two('+','-')
        sums.append(total)
    return norm,sums


def quotient(obj):
    w,h=obj['width'],obj['height']
    d,p=tile_bonds(w,h,(0,1))
    assert len(obj['tensors'])==w*h and w%2==h%2==0
    norm,(hd,hp)=contract(obj['tensors'],(d,p))
    assert hp<0
    g=Fraction(2*hd+3*w*h*norm,-2*hp)
    return g


def small_tile_check():
    # A two-row fixture admits a full spin-basis calculation by swap operators.
    tensors = []
    for i in range(8):
        left = 1 if i == 0 else 2
        right = 1 if i == 7 else 2
        tensors.append([[[((3*i + 7*a + 2*b + 5*k + a*b + 2*k*b) % 11) - 5
                          for b in range(right)] for a in range(left)] for k in (0,1)])
    vector = {}
    for bits in product((0,1), repeat=8):
        row = [1]
        for site, spin in enumerate(bits):
            matrix = tensors[site][spin]
            row = [sum(r*matrix[i][j] for i,r in enumerate(row)) for j in range(len(matrix[0]))]
        vector[bits] = row[0]
    norm = sum(v*v for v in vector.values())
    def swap_energy(bonds):
        value = 0
        for i,j in bonds:
            for bits,v in vector.items():
                t = list(bits)
                t[i],t[j] = t[j],t[i]
                value += v*(2*vector[tuple(t)]-v)
        return value
    bonds = tile_bonds(4,2,(0,1))
    assert contract(tensors,bonds) == (norm,[swap_energy(family) for family in bonds])


def enclosure(x, places=12):
    unit = 10**places
    lower = x.numerator * unit // x.denominator
    return [str(Fraction(lower, unit)), str(Fraction(lower+1, unit))]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled')
    small_tile_check()
    with gzip.open(Path(__file__).with_name('planar-tile.json.gz'), 'rt') as stream:
        obj = json.load(stream)
    assert (obj['width'],obj['height']) == (4,24)
    ratio = quotient(obj)
    e, bridge = column_energies()
    h = Fraction(9,100)
    finite = ratio*(1+h*(e-bridge/(8*256)))
    limit = ratio*(1+h*e)
    assert 0 < limit < finite < Fraction(612,1000)
    print(json.dumps(dict(plane_ratio=enclosure(ratio), column_energy=str(e),
                          bridge=str(bridge), finite_2048_ceiling=enclosure(finite),
                          limiting_ceiling=enclosure(limit)), indent=2))
