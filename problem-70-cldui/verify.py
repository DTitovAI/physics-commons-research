"""Exact small-dimensional checks for the CLDUI theorem. Requires SymPy."""

from itertools import product
import json

import sympy as sp


Q = sp.Rational
D = 3
PAIRS = list(product(range(D), repeat=2))
ROOTS = (1, sp.I, -1, -sp.I)


def matrix_of_state(block, populations):
    result = sp.zeros(D**2)
    for i, j in PAIRS:
        result[D*i+i, D*j+j] = block[i, j]
        if i != j:
            result[D*i+j, D*i+j] = populations[i, j]
    return result


def partial_transpose(matrix):
    return sp.Matrix(D**2, D**2, lambda k, l:
                     matrix[D*(k//D)+l%D, D*(l//D)+k%D])


def phase_average():
    """Compute each matrix-entry multiplier by explicitly summing 4^3 rotations."""
    factors = sp.zeros(D**2)
    phases = list(product(range(4), repeat=D))
    for i, j in PAIRS:
        for k, l in PAIRS:
            total = sum(ROOTS[(a[i]-a[j]-a[k]+a[l]) % 4] for a in phases)
            factors[D*i+j, D*k+l] = sp.sympify(total)/len(phases)
    return factors


def appt_minors(eigenvalues):
    """Both Hildebrand LMIs in 3 x 3, with strictly positive leading minors."""
    a,b,c,d,e,f,g,h,i = sorted(eigenvalues, reverse=True)
    first = sp.Matrix([[2*i,h-a,f-b],[h-a,2*g,e-c],[f-b,e-c,2*d]])
    second = sp.Matrix([[2*i,h-a,g-b],[h-a,2*f,e-c],[g-b,e-c,2*d]])
    result = [[matrix[:k,:k].det() for k in (1,2,3)] for matrix in (first,second)]
    assert all(value > 0 for row in result for value in row)
    return result


def rational_populations(low=1):
    entries = {(i,j): sp.S.One for i,j in PAIRS if i != j}
    entries[0,1] = sp.sympify(low)
    return entries


def verify_decomposition(block, populations, factor, shift, multipliers):
    target = matrix_of_state(block, populations)
    gap = (factor*factor.H + shift*sp.eye(D) - block).applyfunc(sp.simplify)
    assert gap == sp.zeros(D)
    smallest, second = sorted(populations.values())[:2]
    weights = [sp.S.One] * D
    if smallest < second:
        source, _ = min(populations, key=populations.get)
        weights[source] = sp.sqrt(smallest/second)
    total = sp.zeros(D**2)
    for column in range(factor.cols):
        z = factor[:,column]
        left = sp.zeros(D,1)
        right = sp.zeros(D,1)
        for j, value in enumerate(z):
            if value != 0:
                modulus = sp.Abs(value)
                left[j] = value/modulus * sp.sqrt(weights[j]*modulus)
                right[j] = sp.sqrt(modulus/weights[j])
        vector = sp.kronecker_product(left, right)
        total += (vector*vector.H).multiply_elementwise(multipliers)
    residual = (target-total).applyfunc(sp.simplify)
    assert residual == sp.diag(*residual.diagonal())
    assert all(value >= 0 for value in residual.diagonal())
    assert all(residual[D*i+i,D*i+i] == shift for i in range(D))
    assert total.applyfunc(sp.simplify) + residual == target
    return min(residual[D*i+j,D*i+j] for i,j in PAIRS if i != j)


def example_near(multipliers):
    z = sp.Matrix([2,2,1])/3
    P = z*z.H
    low, high = Q(1,4), Q(100,81)
    block = low*sp.eye(D) + (high-low)*P
    populations = rational_populations()
    spectrum = [high,low,low,*populations.values()]
    assert block.eigenvals() == {high:1,low:2}
    minors = appt_minors(spectrum)
    compare = sp.Matrix(D,D,lambda i,j: block[i,i] if i == j else -abs(block[i,j]))
    assert compare.det() == -Q(10272811,1549681956)
    assert high+1 == Q(181,81) and high+1 > 3*low+1
    assert partial_transpose(matrix_of_state(block,populations)).is_positive_definite
    factor = sp.eye(D)/2 + Q(11,18)*P
    residual = verify_decomposition(block,populations,factor,0,multipliers)
    return {'minors':minors,'comparison_determinant':compare.det(),
            'minimum_directed_residual':residual}


def example_far(multipliers):
    # Distinct directed populations, complex matched coherences, shifted factor.
    z = sp.Matrix([2,2,1])/3
    w = sp.Matrix([1,-1,0])
    P, T = z*z.H, w*w.H/2
    U = sp.diag(1,sp.I,-1)
    low, mid, high = Q(1,16), Q(5,8), Q(17,16)
    block = U*(low*sp.eye(D) + (high-low)*P + (mid-low)*T)*U.H
    factor = U*(P+Q(3,4)*T)*U.H
    populations = rational_populations(Q(81,100))
    assert block.eigenvals() == {low:1,mid:1,high:1}
    assert high > 9*low
    minors = appt_minors([high,mid,low,*populations.values()])
    residual = verify_decomposition(block,populations,factor,low,multipliers)
    return {'minors':minors,'minimum_directed_residual':residual}


def sharp_factor_and_scope():
    z = sp.Matrix([sp.sqrt(Q(3,8)),sp.sqrt(Q(3,8)),Q(1,2)])
    P = sp.eye(D)-z*z.H
    sharp = sum(sp.Abs(P[0,j]*P[1,j]) for j in range(D))
    assert sharp == Q(9,16)

    # Failed-criterion direction. Build the claimed orientation directly.
    bell = sp.zeros(D**2,1)
    bell[0] = bell[4] = 1
    state = sp.eye(D**2) + Q(3,2)*bell*bell.H
    minor = partial_transpose(state).extract([1,3],[1,3]).det()
    assert state.eigenvals() == {4:1,1:8} and minor == -Q(5,4)

    # Passing the criterion does not ensure that every orientation is PPT.
    state = sp.eye(D**2)
    for j in (1,2):
        vec = sp.zeros(D**2,1)
        vec[j], vec[D*j] = 1,-1
        state += vec*vec.H
    test = sp.zeros(D**2,1)
    test[0],test[4],test[8] = 2,1,1
    witness = (test.H*partial_transpose(state)*test)[0]/test.dot(test)
    assert state.eigenvals() == {3:2,1:7} and witness == -Q(1,3)
    return {'row_overlap':sharp,'reverse_minor':minor,'unrestricted_npt_expectation':witness}


if __name__ == '__main__':
    rotations = phase_average()
    results = {'near':example_near(rotations),'far':example_far(rotations),
               'sharpness_and_scope':sharp_factor_and_scope()}
    print(json.dumps(results, default=str, indent=2))
