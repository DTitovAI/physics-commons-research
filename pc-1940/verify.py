"""Exact layout checks and an independent, unsymmetrized complex moment SDP."""
from fractions import Fraction as F
from itertools import product
import json
import cvxpy as cp
import numpy as np
import sympy as sp


def compare_exact(weights, b, r):
    w = sum(weights)
    peak = max(0,2*max(weights)-w)
    z0 = abs(r)*w*w/(2*b+r*w)
    def scalar(z):
        return (w*w-z*z)/(2*b+r*w-abs(r)*z)**2
    discrete = F(0)
    imbalances = set()
    # Enumerate physical supports directly in the normalized field variables.
    for bits in product((0,1), repeat=len(weights)):
        active = sum(x*wi for x,wi in zip(bits,weights))
        imbalances.add(abs(w-2*active))
        field = [x/(b+r*active) for x in bits]
        weighted_sum = sum(wi*yi for wi,yi in zip(weights,field))
        assert all(yi*(b*yi+r*weighted_sum-1)==0 for yi in field)
        value = sum(weights[i]*weights[j]*(field[i]-field[j])**2
                    for i in range(len(field)) for j in range(i))
        discrete = max(discrete,value)
    relaxed = scalar(max(peak,z0))
    assert discrete == max(scalar(z) for z in imbalances)
    assert (discrete == relaxed) == (max(peak,z0) in imbalances)
    return discrete,relaxed


def unsymmetrized(weights, b, r):
    w = np.array(weights, dtype=float)
    n = len(w)
    # Original complex currents, including the factor -i in the impedance.
    u = np.sqrt(w)
    z = -1j*(float(b)*np.eye(n)+float(r)*np.outer(u,u))
    contrast = w.sum()*np.eye(n)-np.outer(u,u)
    p = cp.Variable((n,1), complex=True)
    x = cp.Variable((n,n), hermitian=True)
    moment = cp.bmat([[np.ones((1,1)),p.H],[p,x]])
    balance = cp.diag(z @ x)-cp.multiply(u,cp.conj(p[:,0]))
    problem = cp.Problem(cp.Maximize(cp.real(cp.trace(contrast@x))),
                         [moment >> 0, cp.real(balance)==0, cp.imag(balance)==0])
    records = {}
    for solver,settings in [('CLARABEL',dict(tol_gap_abs=2e-8,tol_gap_rel=2e-8,tol_feas=2e-8)),
                            ('SCS',dict(eps=2e-8,max_iters=150000))]:
        value = problem.solve(solver=solver,**settings)
        assert problem.status in ('optimal','optimal_inaccurate')
        records[solver] = {'objective':float(value),'status':problem.status}
    return records


def main():
    n,k,b_sym,r_sym = sp.symbols('n k b r')
    d = b_sym+r_sym*n
    physical = k*(n-k)/(b_sym+r_sym*k)**2
    margin = (n*b_sym-(2*b_sym+n*r_sym)*k)**2/(4*b_sym*d*(b_sym+r_sym*k)**2)
    assert sp.cancel(n**2/(4*b_sym*d)-physical-margin)==0
    W,z,C,R = sp.symbols('W z C R')
    value = (W**2-z**2)/(C-R*z)**2
    assert sp.cancel(sp.diff(value,z)-2*(R*W**2-C*z)/(C-R*z)**3)==0
    examples = [
        ((1,1,1),F(3,4)), ((1,1,1),F(1,4)), ((1,1,1),F(-1,5)),
        ((1,1,1,1,1),F(0)), ((1,1,1,1),F(0)),
        ((1,2,2,4),F(0)), ((2,3,3,4),F(0)), ((1,1,7),F(0)),
        ((1,1,7),F(-1,10)), ((2,3,4,6),F(1,5)), ((1,2,4,8),F(-1,20)),
        ((1,1,2,3,5,8),F(1,40)), ((1,3,4),F(1,3)),
    ]
    worst = 0.
    selected = []
    for ix,(weights,r) in enumerate(examples):
        b = 1-r if ix<5 else F(1)
        actual,upper = compare_exact(weights,b,r)
        records = unsymmetrized(weights,b,r)
        for record in records.values():
            error = abs(record['objective']-float(upper))/max(1.,float(upper))
            worst = max(worst,error)
            assert error<4e-7,(weights,r,record,upper)
        selected.append({'weights':weights,'b':str(b),'r':str(r),'physical':str(actual),
                         'relaxed':str(upper),'solvers':records})
    # A separate exact exercise over unequal weights, both coupling signs,
    # and cases where a dominant port prevents a polygon from closing.
    count = 0
    for w in product(range(1,4),repeat=4):
        for r in (F(-1,sum(w)+1),F(0),F(1,5)):
            compare_exact(w,F(1),r)
            count += 1
    assert selected[0]['physical']=='2' and selected[0]['relaxed']=='18/5'
    print(json.dumps({'symbolic_identities':['squared gap','weighted derivative'],
                      'exact_cases':count+len(examples),'complex_sdps':len(examples),
                      'largest_relative_solver_error':worst,'cases':selected},indent=2))


if __name__=='__main__':
    main()
