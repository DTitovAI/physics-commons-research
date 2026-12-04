"""Exact checks plus an independent NumPy first-order mode calculation."""

import itertools
import json
import math
from fractions import Fraction as Q

import numpy as np


def intercept_weights(nodes):
    return [math.prod(-y/(x-y) for y in nodes if y != x) for x in nodes]


def quartic(x, strengths, gaps, slopes, damping):
    # Independent direct expansion of det(s^2 I + s*Gamma + K).
    # For this test Gamma has diagonal g,h and off-diagonal t/sqrt(A1*A2).
    # Rational representation avoids evaluating square roots.
    a,b = strengths
    p,q = [v+w*x for v,w in zip(gaps,slopes)]
    g,h,t = damping
    m,n = a+p,b+q
    return [m*n-a*b, g*n+h*m-2*t, m+n+g*h-t*t/(a*b), g+h, Q(1)]


def ambiguous_models(left, right):
    # Valid for every two distinct positive squared wave numbers.
    T = 16*(1+left+right+left*right)
    active = T/2 - 2*(left+right)
    gap = 2*left*right/active
    other = T-active-gap
    assert min(active, gap, other) > 0
    return (([T/2,T/2],[0,0],[1,4]),([active,other],[0,gap],[2,3]))


def from_damped_modes(nodes, model):
    # Simulate observed poles by diagonalizing the full first-order ODE operator.
    strengths,gaps,slopes = [np.asarray(row,dtype=float) for row in model]
    c = np.sqrt(strengths)
    measured = []
    for node in nodes:
        x = float(node)
        K = np.outer(c,c) + np.diag(gaps+x*slopes)
        gamma = np.array([[.8+.03*x,.4],[.4,1.4+.02*x]])
        evolution = np.block([[np.zeros((2,2)),np.eye(2)],[-K,-gamma]])
        poles = np.linalg.eigvals(evolution)
        assert all(s.real<0 for s in poles)
        measured.append(np.prod(poles))
    intercept = sum(float(w)*v for w,v in zip(intercept_weights(nodes),measured))
    exact = float(strengths[0]*gaps[1])
    assert abs(intercept-exact)<1e-9
    value = round(float(intercept.real),10)
    return value if value else 0.0


def main():
    grids = 0
    for raw in itertools.combinations(range(1,13),3):
        nodes = [Q(i,3) for i in raw]
        left,mid,right = nodes
        weights = intercept_weights(nodes)
        assert weights[0] > 0 > weights[1] and weights[2] > 0
        assert sum(weights) == 1
        assert sum(abs(w) for w in weights) == 1+2*left*right/((mid-left)*(right-mid))
        center_bound = 1+8*left*right/(right-left)**2
        assert sum(abs(w) for w in weights) >= center_bound
        A,B = ambiguous_models(left,right)
        for gamma in (Q(0), Q(1,8), Q(13,7)):
            damping = [gamma,gamma,Q(0)]
            for x in (left,right):
                assert quartic(x,*A,damping) == quartic(x,*B,damping)
            assert quartic(mid,*A,damping) != quartic(mid,*B,damping)
        # Mixed, k-dependent, positive definite damping. Direct constant terms.
        for model in [A,B]:
            obs = [quartic(x,*model,[1+x,2+x,Q(1,3)])[0] for x in nodes]
            exact = quartic(Q(0),*model,[Q(0)]*3)[0]
            assert sum(w*y for w,y in zip(weights,obs)) == exact
            # All eight endpoints of the simultaneous interval box.
            corners = [sum(w*(v+d) for w,v,d in zip(weights,obs,delta))
                       for delta in itertools.product([Q(-1,5),Q(1,5)],repeat=3)]
            assert max(corners)-exact == exact-min(corners) == sum(map(abs,weights))/5
        grids += 1
    scale = (Q(1,2),Q(1,2),Q(0))
    A = ([Q(8),Q(8)],[0,0],[1,4])
    B = ([Q(2),Q(12)],[0,2],[2,3])
    nodes = list(map(Q,(1,2,3)))
    spectra = [[quartic(x,*m,scale) for x in nodes] for m in [A,B]]
    slab_nodes = list(map(Q,(1,9,25)))
    slab_weights = intercept_weights(slab_nodes)
    assert sum(abs(w) for w in slab_weights)==Q(89,64)
    print(json.dumps({"exact_three_node_grids": grids,
        "models":["two_mobile","carrier_plus_dispersive_phonon"],
        "example_quartics_ascending":[[list(map(str,c)) for c in row] for row in spectra],
        "weights":list(map(str,intercept_weights(nodes))),
        "intercepts":[str(sum(w*c[0] for w,c in zip(intercept_weights(nodes),row))) for row in spectra],
        "confined_slab_odd_modes":{
        "squared_wave_number_nodes":list(map(str,slab_nodes)),
        "weights":list(map(str,slab_weights)),
        "worst_case_error_factor":str(sum(map(abs,slab_weights))),
        "recovered_intercepts_from_damped_ODE":[from_damped_modes(slab_nodes,m) for m in (A,B)]},
        "example_uniform_absolute_product_error":"1/4",
        "intercept_error":"7/4"},indent=2))


if __name__ == "__main__":
    main()
