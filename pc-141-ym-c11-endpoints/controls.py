"""Test short periods and the contribution of the endpoint constraint."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
cert = run_path(str(Path(__file__).resolve().with_name("certificate.py")))
check = cert["check"]
a = cert["a"]
c = cert["c"]
t = cert["t"]
r = cert["r"]
w = cert["w"]
b = cert["b"]
alpha = cert["alpha"]
routes = cert["routes"]
charge = cert["charge"]

def ablation():
    # Preserve alpha, zeta but give all endpoint weight back to the triple.

    old_w = w+b/4
    check(4*t+8*old_w == alpha, 'scalar coefficient changed')
    # Input 0002 in the corner type (3,1,1,bar3).
    z = (0,0,0,2)
    tau = (3,1,1,-3)
    out = routes(z,tau)
    pivot = c*c/(c-a-t)-c
    for y,v in out.items():
        check(y[0] == y[1] == y[2] and y[3] != y[0], 'single triple')
        n = sum(j != 0 for j in y)
        h = sum(j > 2 for j in y)
        gap = a+t*n+r*h+8*old_w-c
        check(gap > 0, 'output status')
        pivot -= v*v/gap
    check(F('-.0841') < pivot < F('-.0840'), 'ablation pivot')
    print('fixed scalar coefficient, no end condition: pivot in (-.0841,-.0840)')


def incidences(L):
    def move(x,i,t=1):
        v=list(x)
        v[i]=(v[i]+t)%L
        return tuple(v)
    def face(x,i,j):
        return (x,min(i,j),max(i,j))
    def boundary(f):
        x,i,j=f
        return {(x,i),(move(x,j),i),(x,j),(move(x,i),j)}
    def incident(e):
        x,i=e
        return {face(move(x,j,t),i,j) for j in range(4) if j!=i for t in (-1,0)}
    count=0
    origin=(0,)*4
    for time in range(4):
        for i,j in combinations([h for h in range(4) if h!=time],2):
            p=face(origin,i,j)
            edges=boundary(p)
            translated=boundary(face(move(origin,time),i,j))
            check(len(edges)==4 and not edges&translated, 'slice disjointness')
            neighbours=set()
            for e in edges:
                faces=incident(e)
                check(len(faces)==6 and p in faces, 'face count')
                spatial=[q for q in faces if time not in q[1:]]
                check(len(spatial)==4,'spatial count')
                for u,v in combinations(faces,2):
                    check(boundary(u)&boundary(v)=={e}, 'shared edge')
                neighbours.update(faces-{p})
            check(len(neighbours)==20,'external faces')
            joining=[boundary(u) for u in neighbours if boundary(u)&translated]
            check(len(joining)==4,'connecting faces')
            for q in joining:
                check(len(q&edges)==len(q&translated)==1,'single side')
                check(len([e for e in q if e[1]==time])==2,'connectors')
            count+=1
    return count

if __name__=='__main__':
    print('short-period incidence tests',sum(incidences(L) for L in range(3,9)))
    ablation()
    for degree in (24,28,32,36,40):
        succeeds=charge(F('0.455'),N=degree,verbose=False)
        check(succeeds==(degree>=28),'degree test')
        print('Taylor degree',degree,'certifies 91/200',succeeds)
