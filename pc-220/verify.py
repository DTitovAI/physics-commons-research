"""Exact support tests and numerical unitary completions for the three-channel theorem."""
import itertools
import json
import math
from fractions import Fraction

import numpy as np


def hidden_count(x, y, z):
    if not all(0 <= a <= 1 for a in (x,y,z)):
        return None
    s, t = x*x + y*y + z*z, 2*x*y*z
    if s-t > 1:
        return None
    present = sum(v > 0 for v in (x,y,z))
    if present < 2:
        return present
    return 1 if present == 3 and s+t <= 1 else 2


def gram(x, y, z, t):
    phase = complex(t, math.sqrt(max(0,1-t*t)))
    return np.array([[1, x, y], [x, 1, z*phase], [y, z*phase.conjugate(), 1]])


def optimal(x, y, z):
    prod = 2*x*y*z
    t = max(-1.0,min(1.0,(x*x+y*y+z*z-1)/prod)) if prod else 0.
    r = gram(x,y,z,t)
    lam = np.linalg.eigvalsh(r)
    assert lam[0] >= -1e-9
    return t, r/lam[-1], 1-1/lam[-1]


def single_defect(x,y,z):
    present = [i for i,v in enumerate((x,y,z)) if v]
    if len(present) == 3:
        return np.array([x*y/z, x*z/y, y*z/x])
    s = np.zeros(3)
    if present:
        i = present[0]
        s[list(((0,1),(0,2),(1,2))[i])] = (x,y,z)[i]
    return s


def allowed_phase(moduli, g):
    x,y,z = moduli
    if min(g) <= 0 or max(g) > 1 or min(moduli)<0 or max(moduli)>1:
        return None
    a,b,c = (1-g)/g
    if min(a*b-x*x,a*c-y*y,b*c-z*z) < -1e-11:
        return None
    light = x*x+y*y+z*z-1
    heavy = a*b*c-a*z*z-b*y*y-c*x*x
    k = 2*x*y*z
    if not k:
        return (-1.,1.) if light<=1e-11 and heavy>=-1e-11 else None
    lo, hi = max(-1.,light/k),min(1.,heavy/k)
    return (lo,hi) if lo<=hi+1e-9 else None


def minor_witness(bounds, x, y, z):
    ce,cm,ct = bounds
    return math.sqrt(cm*ct)*max(0,ce*x*y-(1-ce)*z)


def check():
    counts = {"infeasible":0,"0":0,"1":0,"2":0}
    phases_checked = 0
    for q in itertools.product((Fraction(i,16) for i in range(17)), repeat=3):
        n = hidden_count(*q)
        counts["infeasible" if n is None else str(n)] += 1
        x,y,z = map(float,q)
        if n is None:
            assert np.linalg.eigvalsh(gram(x,y,z,1))[0]<-1e-10
            continue
        t, gmat, delta = optimal(x,y,z)
        assert np.linalg.eigvalsh(gmat)[0]>=-1e-10
        defects = np.linalg.eigvalsh(np.eye(3)-gmat)
        assert defects[0]>=-1e-10 and defects[0]<1e-10
        for trial_t in np.linspace(t,1.,9):
            trial_lam = np.linalg.eigvalsh(gram(x,y,z,trial_t))
            assert delta <= 1-1/trial_lam[-1]+1e-10
            phases_checked += 1
        if n is not None and n <= 1:
            s = single_defect(x,y,z)
            v = np.sqrt(s/(1+s))
            rank_one_light = np.eye(3)-np.outer(v,v)
            assert np.linalg.eigvalsh(rank_one_light)[0]>=-1e-10
            g = np.diag(rank_one_light)
            normalized = np.abs(rank_one_light/np.sqrt(np.outer(g,g)))
            assert np.allclose([normalized[0,1],normalized[0,2],normalized[1,2]], [x,y,z])
    rng = np.random.default_rng(266220)
    trials = 3000
    for j in range(trials):
        d = 3 + (j%3+1)
        u = np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
        nlight = u[:3,:3]
        gmat = nlight @ nlight.conj().T
        g = np.diag(gmat).real
        r = gmat/np.sqrt(np.outer(g,g))
        x,y,z = abs(r[0,1]),abs(r[0,2]),abs(r[1,2])
        actual_cos = (r[0,1]*r[1,2]*r[2,0]).real/(x*y*z)
        phase_interval = allowed_phase((x,y,z),g)
        assert phase_interval is not None
        assert phase_interval[0]-1e-7 <= actual_cos <= phase_interval[1]+1e-7
        _,_,lower = optimal(x,y,z)
        assert lower <= 1-min(g)+1e-10
        spec = np.linalg.eigvalsh(np.eye(3)-gmat)
        assert minor_witness(g,x,y,z) <= spec[-1]*spec[-2]+1e-10
        if d == 4:
            assert abs(1+actual_cos)<1e-8
            assert np.allclose(single_defect(x,y,z),(1-g)/g,atol=1e-8)
    x,y,z = .001,.001,.000001
    s = single_defect(x,y,z)
    t,gmat,lower = optimal(x,y,z)
    remainder = sorted(np.linalg.eigvalsh(np.eye(3)-gmat),reverse=True)
    return {"exact_rational_grid":counts,"trial_phases":phases_checked,
        "random_unitary_blocks":trials,"illustration":{"normalized_probabilities":[x*x,y*y,z*z],
        "one_hidden_g":(1/(1+s)).tolist(),"unrestricted_minimum_worst_deficit":lower,
        "attaining_defect_eigenvalues":remainder,"minimax_cos_loop_phase":t,
        "if_all_g_at_least_0_99_second_defect_eigenvalue_at_least":minor_witness([.99]*3,x,y,z)/.03}}


if __name__=="__main__":
    print(json.dumps(check(),indent=2))
