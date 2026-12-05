"""Recover an exact primitive representation of a stored physical Pauli polynomial."""
from fractions import Fraction as F
from math import lcm
import numpy as np
from scipy.linalg import qr
from flint import fmpq_mat,fmpq
from quadratic import expanded_atoms
from bootstrap import terms


def solve_weights(old,initial,desired,g):
    atoms=expanded_atoms(old['points'],old['extra'],old['operators'])
    current=terms(old,initial)
    keys=sorted(set().union(*(a.keys() for a in atoms),desired,current))
    ix={k:j for j,k in enumerate(keys)}
    rows=[{} for _ in range(len(keys)+3)]
    for col,(op,atom) in enumerate(zip(old['operators'],atoms)):
        for k,v in atom.items():rows[ix[k]][col]=v
        if op[0]=='q':rows[-3][col]=F(1)
        if op[0]=='p':rows[-2][col]=F(1)
        if op[0] in ('v','w'):rows[-1][col]=F(1 if op[0]=='v' else 1,1 if op[0]=='v' else 2)
    rhs=[desired.get(k,0)-current.get(k,0) for k in keys]+[F(0)]*3
    numerical=np.zeros((len(rows),len(atoms)))
    for i,row in enumerate(rows):
        for j,v in row.items():numerical[i,j]=float(v)
    _,r,piv=qr(numerical,mode='economic',pivoting=True,check_finite=False)
    rank=int(np.sum(np.abs(r.diagonal())>1e-9))
    cols=list(map(int,piv[:rank]))
    _,_,order=qr(numerical[:,cols].T,mode='economic',pivoting=True,check_finite=False)
    rr=list(map(int,order[:rank]))
    def q(v):
        v=F(v)
        return fmpq(v.numerator,v.denominator)
    system=fmpq_mat([[q(rows[i].get(j,0)) for j in cols] for i in rr])
    right=fmpq_mat([[q(rhs[i])] for i in rr])
    solution=system.solve(right)
    weights=list(initial)
    for k,j in enumerate(cols):
        v=solution[k,0]
        weights[j]+=F(int(v.p),int(v.q))
    assert terms(old,weights)==desired
    for row,t in zip(rows[-3:],[F(1),2*g,F(9,100)]):
        assert sum(weights[j]*v for j,v in row.items())==t
    print('recovered physical polynomial with exact rational rank',rank,flush=True)
    return weights
