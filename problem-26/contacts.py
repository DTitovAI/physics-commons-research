"""Enumerate regular facet contacts of the printed-data reconstruction.

Normals are oriented from the reference tetrahedron toward its touching image.
Indices m refer to translations by the three row vectors of packing.json.
"""

from itertools import combinations, product
from math import gcd
from packing import certificate


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def edges(t):
    return [sub(a,b) for a,b in combinations(t,2)]


def axes(t,u):
    normals = [cross(sub(b,a),sub(c,a)) for body in (t,u) for a,b,c in combinations(body,3)]
    normals.extend(cross(v,w) for v in edges(t) for w in edges(u))
    out = set()
    for a in normals:
        div = gcd(*a)
        if div:
            sign = 1 if next(v for v in a if v)>0 else -1
            out.add(tuple(v//div*sign for v in a))
    return out


def contacts():
    pack = certificate()
    cell, tets = pack["lattice"], pack["tetrahedra"]
    results = []
    for i,t in enumerate(tets):
        for j in range(i,len(tets)):
            u = tets[j]
            intervals = []
            for axis in axes(t,u):
                ts = [dot(axis,p) for p in t]
                us = [dot(axis,p) for p in u]
                intervals.append((axis,min(ts)-max(us),max(ts)-min(us)))
            for m in product(range(-2,3),repeat=3):
                if i==j and m<=(0,0,0):
                    continue
                shift = [sum(v[k]*h for v,h in zip(cell,m)) for k in range(3)]
                normals = []
                for axis,lo,hi in intervals:
                    pos = dot(axis,shift)
                    if pos<lo or pos>hi:
                        break
                    if pos==hi:
                        normals.append(axis)
                    elif pos==lo:
                        normals.append(tuple(-v for v in axis))
                else:
                    if len(normals)==1:
                        results.append((i,j,m,normals[0]))
    return results


if __name__=="__main__":
    for row in contacts():
        print(*row)
