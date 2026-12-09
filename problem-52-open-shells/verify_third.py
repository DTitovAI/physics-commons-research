"""Certified intervals on every occupation of shell three at first order.

NumPy supplies candidate Cholesky factors and vectors. Acceptance uses
integer matrix products with overflow checks, and integer inequalities.
"""
from fractions import Fraction as F
import numpy as np

from hydrogen_shell import Shell, GRID
from leakage import uniform_threshold
from verify import first_order

DEN = 1024
Q = 2**22
CENTRES = [0, 886, 1836, 2924, 4078, 5299, 6607, 7982, 9423, 11086,
           12829, 14657, 16570, 18563, 20666, 22848, 25115, 27468, 29900]


def lower_check(h, c):
    d = len(h)
    shifted = h.astype(float)/GRID
    shifted[np.diag_indices(d)] -= (c-1)/DEN
    candidate = np.linalg.cholesky(shifted)
    q = np.rint(Q*candidate).astype(np.int64)
    assert d*int(np.max(np.abs(q)))**2 < 2**62
    prod = q @ q.T
    units=Q**2//GRID
    assert int(np.max(np.abs(h)))*units+abs(c-1)*Q**2//DEN < 2**62
    remainder = h*units
    remainder[np.diag_indices(d)] -= (c-1)*Q**2//DEN
    remainder -= prod
    assert d*int(np.max(np.abs(remainder))) < 2**62
    bound = int(np.max(np.abs(remainder).sum(axis=1)))+d*units
    assert bound < Q**2//DEN, ("Cholesky certificate failed",d,c,bound)


def upper_check(h,c,v):
    q = np.rint(2**20*v).astype(np.int64)
    dim=len(q)
    norm=sum(int(x)**2 for x in q)
    assert norm>0
    # Python integers cover the unbounded final numerator.
    numerator = 0
    for i, row in enumerate(h):
        col = np.flatnonzero(row)
        numerator += int(q[i])*sum(int(row[j])*int(q[j]) for j in col)
    return (numerator+dim*norm)*DEN < (c+2)*GRID*norm


def verify():
    reference=Shell(2)
    for k in range(9):
        _,matrix=reference.matrix(k)
        lo,hi=first_order()[k+2]
        c=round(((lo+hi)/2-reference.core)*DEN)
        lower_check(matrix,c)
        _,vec=np.linalg.eigh(matrix.astype(float)/GRID)
        assert upper_check(matrix,c,vec[:,0])
    shell=Shell(3)
    assert shell.core == F(2455271,279936)
    for k,c in enumerate(CENTRES):
        states,h=shell.matrix(k)
        has_upper=False
        for parity in (0,1):
            ids=[i for i,d in enumerate(states) if sum(shell.orbs[j][1] for j in d)%2==parity]
            if not ids:
                continue
            v=h[np.ix_(ids,ids)]
            lower_check(v,c)
            if not has_upper:
                _,vec=np.linalg.eigh(v.astype(float)/GRID)
                has_upper=upper_check(v,c,vec[:,0])
        assert has_upper, ("No verified trial vector", k)
        print(f"valence={k:2d} dimension={len(states):4d} eigenvalue in "
              f"({c-2}/{DEN},{c+2}/{DEN}) above core",flush=True)
    gaps=[F(CENTRES[k-1]+CENTRES[k+1]-2*CENTRES[k]-8,DEN) for k in range(1,18)]
    assert min(gaps)==F(7,128)
    print("Certified first-order curvature for N=11,...,27 at least",min(gaps))
    # All neighboring sectors have sigma <= 3, N<=28 and free gap >=7/288.
    kmax=2*28*(28*27//2)*3
    gmin=F(7,288)
    threshold=10**8
    assert kmax<=252**2 and gmin>F(252,threshold)
    assert threshold*min(gaps)>2*kmax/(gmin-F(252,threshold))
    assert shell.core+F(CENTRES[-1]+2,DEN)<38
    improved=uniform_threshold(gaps)
    assert improved<=200000
    print("D_N(Z)>0 for every 11<=N<=27 and real Z>=200000.")


if __name__ == "__main__":
    verify()
