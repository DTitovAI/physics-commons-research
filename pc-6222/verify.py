"""Check the optical witness by local loss maps in the Fock basis (SymPy 1.14)."""

import json
from collections import defaultdict
from itertools import product
from math import comb, factorial

import sympy as sp

Q = sp.Rational


def loss_coefficient(i, j, lost, amplitude):
    return (sp.sqrt(comb(i, lost) * comb(j, lost))
            * (1-amplitude**2)**lost * amplitude**(i+j-2*lost))


def apply_local_losses(delta, incident, transmissions):
    """Propagate the finite correction to the unnormalized optical density matrix."""
    g, h = incident
    a, b = transmissions
    density = defaultdict(lambda: sp.S.Zero)
    for n, weight in enumerate(delta):
        if not weight:
            continue
        amplitudes = [g**i * h**(n-i) / sp.sqrt(factorial(i)*factorial(n-i))
                      for i in range(n+1)]
        for i in range(n+1):
            for j in range(n+1):
                element = weight * amplitudes[i] * amplitudes[j]
                for k in range(min(i,j)+1):
                    left = loss_coefficient(i, j, k, a)
                    for l in range(min(n-i,n-j)+1):
                        right = loss_coefficient(n-i, n-j, l, b)
                        key = (i-k, n-i-l, j-k, n-j-l)
                        density[key] += element * left * right
    return density


def check_fock_sector(floor, delta, transmissions):
    floor = sp.sympify(floor)
    delta = [sp.sympify(x) for x in delta]
    transmissions = tuple(map(sp.sympify, transmissions))
    m = len(delta)-1
    ell = m-1
    incident = (Q(3,5), Q(4,5))
    a, b = [g*s for g,s in zip(incident,transmissions)]
    u = sum(g**2 for g in incident) - a**2-b**2
    rho = apply_local_losses(delta, incident, transmissions)
    finite_trace = sum(value for (i,j,k,l),value in rho.items() if i==k and j==l)
    assert sp.simplify(finite_trace - sum(x/factorial(i) for i,x in enumerate(delta))) == 0

    def density(i, j, k, l):
        # A constant herald passes the original phase-averaged coherent product.
        # Phase integration forces conservation of total photon number.
        coherent = (floor * sp.exp(u) * a**(i+k) * b**(j+l)
                    / sp.sqrt(factorial(i)*factorial(j)*factorial(k)*factorial(l))
                    if i+j == k+l else 0)
        return rho[(i,j,k,l)] + coherent

    block = sp.Matrix(3, 3, lambda i,j: density(i+ell,j,j+ell,i))
    factors = sp.diag(*[(a*b)**i / sp.sqrt(factorial(i+ell)*factorial(i))
                        for i in range(3)])
    hankel_from_fock = (factors.inv() * block * factors.inv() / a**(2*ell)).applyfunc(sp.simplify)

    def shift(n):
        return floor * sp.exp(u) + sum(u**r * delta[n+r] / factorial(r)
                                       for r in range(max(0,m-n+1)))

    reference = sp.Matrix(3, 3, lambda i,j: shift(i+j+ell))
    assert (hankel_from_fock-reference).applyfunc(sp.simplify) == sp.zeros(3)
    project = sp.Matrix([[1,0],[0,1],[0,-1]])
    compression = project.T * hankel_from_fock * project
    assert sp.simplify(compression.det()+delta[m]**2) == 0
    return 9


def check_loss_maps():
    transmissions = [(1,1), (Q(3,5),Q(4,5)), (Q(1,20),Q(7,8)), (Q(4,5),Q(1,9))]
    # delta is the deviation from the constant response. Every h is in [0,1].
    responses = [
        (0,[0,Q(1,2)]),
        (Q(1,2),[Q(1,2),0,Q(1,2)]),
        (Q(3,4),[-Q(1,2),0,Q(1,8),-Q(1,4)]),
        (Q(1,5),[Q(1,5),-Q(1,10),0,Q(3,10),Q(2,5)]),
    ]
    elements = 0
    for floor,delta in responses:
        assert all(0 <= floor+x <= 1 for x in delta)
        for transmissions_ab in transmissions:
            elements += check_fock_sector(floor, delta, transmissions_ab)
    return {'last_nonflat_sidebands': [1,2,3,4], 'transmission_pairs': len(transmissions),
            'physical_partial_transpose_entries_checked': elements,
            'exact_negative_determinants': len(transmissions)*len(responses)}


def check_nonflat_and_intensity():
    # For the ideal example, the transmitted g2 is invariant under thinning.
    z = sp.E/2+Q(3,4)
    first = (sp.E/2+Q(1,2))/z
    second_factorial = (sp.E/2+Q(1,2))/z
    g2 = sp.simplify(second_factorial/first**2)
    assert sp.simplify(g2-(sp.E+Q(3,2))/(sp.E+1)) == 0
    assert sp.simplify(g2 - 1 - 1/(2*(1+sp.E))) == 0
    epsilon = Q(1,200)
    # The terms beyond order 3 of exp(1) have successive ratio <= 1/4.
    exp_bound = Q(11,4)
    assert 1+1+Q(1,2)+Q(1,6)/(1-Q(1,4)) < exp_bound
    residual = (Q(1,2)-(2*exp_bound-1)*epsilon)**2-4*exp_bound**2*epsilon
    assert residual == Q(12281,160000) and residual > 0
    return {'g2_exact': '(e + 3/2)/(e + 1)', 'g2_decimal': f'{float(g2):.9f}',
            'ideal_rescaled_determinant': '-1/4', 'tail_error': str(epsilon),
            'certified_perturbed_determinant_at_most': str(-residual)}


def check_nonflat_corners():
    """Enclose exp(u) by rational numbers and test finite tails at the calibration limits."""
    bound = -Q(12281,160000)
    cases = 0
    for u in [sp.S.Zero, Q(1,4), Q(9,10), sp.S.One]:
        ex_lo = sum(u**k / factorial(k) for k in range(13))
        ex_hi = ex_lo + u**13 / factorial(13) / (1-u/14)
        for h_one in [0,1]:
            for signs in product([-1,1],repeat=5):
                corrections = [Q(1,2), h_one-Q(1,2), Q(1,2),
                               *(Q(x,200) for x in signs)]
                def shift_correction(n):
                    return sum(u**i * v / factorial(i) for i,v in enumerate(corrections[n:]))
                y = shift_correction(2)-shift_correction(3)
                curvature = shift_correction(3)-2*shift_correction(4)+shift_correction(5)
                upper = ex_hi if curvature >= 0 else ex_lo
                determinant_upper = (upper/2+shift_correction(1))*curvature-y**2
                assert determinant_upper < bound
                cases += 1
    return cases


def check_classical_responses():
    atoms = [(Q(1,3),Q(1,3)), (Q(2,3),Q(1,2))]
    def h(n):
        return sum(w*x**n for x,w in atoms)
    checks = 0
    for n in range(8):
        for k in range(8):
            diff = sum((-1)**j * comb(k,j) * h(n+j) for j in range(k+1))
            assert diff == sum(w*x**n*(1-x)**k for x,w in atoms) and diff >= 0
            checks += 1
    return {'exact_Hausdorff_differences': checks}


if __name__ == '__main__':
    print(json.dumps({'loss_maps':check_loss_maps(), 'sideband_example':check_nonflat_and_intensity(),
                      'nonflat_tail_rational_enclosures':check_nonflat_corners(),
                      'positive_control':check_classical_responses()}, indent=2))
