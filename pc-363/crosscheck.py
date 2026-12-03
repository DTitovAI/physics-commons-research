"""Independent floating-point checks of the Fock estimate and continuum integrals."""
from itertools import combinations
import json
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh, null_space
from scipy.special import xlogy


def finite_fock_check():
    size, occupied = 8, 4
    basis = list(combinations(range(size), occupied))
    index = {tuple_ : i for i, tuple_ in enumerate(basis)}
    capped = [i for i, state in enumerate(basis) if sum(k >= occupied for k in state) <= 1]

    def lift(h):
        result = np.zeros((len(basis), len(basis)))
        for col, state in enumerate(basis):
            for pos, q in enumerate(state):
                rest = state[:pos] + state[pos+1:]
                for p in range(size):
                    if p in rest:
                        continue
                    insertion = sum(k < p for k in rest)
                    updated = rest[:insertion] + (p,) + rest[insertion:]
                    result[index[updated], col] += (-1)**(pos+insertion)*h[p, q]
        return result

    orthogonal, _ = np.linalg.qr(np.random.default_rng(5491).normal(size=(size, size)))
    levels = np.array([-3, -2, -1, -.4, .4, 1, 2, 3])
    H = lift((orthogonal * levels) @ orthogonal.T)
    expected = sum(levels[:occupied])
    assert abs(eigvalsh(H)[0] - expected) < 1e-12
    excess = eigvalsh(H[np.ix_(capped, capped)])[0] - expected
    U = orthogonal[:, :2]
    # Use the optimal two test vectors in the bare empty block for this U.
    left, _, _ = np.linalg.svd(U[occupied:, :], full_matrices=False)
    V = np.vstack([np.zeros_like(left), left])
    det_square = np.linalg.det(V.T @ U)**2
    I = np.eye(len(basis))

    def joint_occupation(modes):
        projection = I.copy()
        for orbital in modes.T:
            projection = projection @ lift(np.outer(orbital, orbital))
        return (projection + projection.T)/2

    PU, PV = joint_occupation(U), joint_occupation(V)
    occupied_basis = null_space(I-PU)
    compressed = eigvalsh(occupied_basis.T @ PV @ occupied_basis)[0]
    min_holes = eigvalsh((2*I-lift(U@U.T))[np.ix_(capped, capped)])[0]
    assert abs(compressed - det_square) < 1e-12
    assert min_holes + 1e-12 >= det_square > 0
    assert excess + 1e-12 >= abs(levels[1])*min_holes
    return {"basis_size":len(basis), "capped_basis_size":len(capped),
            "joint_occupation_minimum":float(compressed), "overlap_determinant_squared":float(det_square),
            "capped_minimum_deep_holes":float(min_holes), "capped_ground_energy_excess":float(excess)}


def kernel_checks():
    xs = [0, .5, .75]
    ys = [1, 1.5, 4]
    def primitive(x,y):
        return xlogy(y+x, y+x) - xlogy(y-x, y-x)
    def target(a,b,c,d):
        return (primitive(b,d)-primitive(b,c)-primitive(a,d)+primitive(a,c))/(np.pi*np.sqrt((b-a)*(d-c)))
    errors = {}
    for N in [80,320,1280]:
        scale = N+.25
        starts = np.arange(1, N+1)
        ends = np.arange(N+1, int(4*scale)+1)
        max_error = 0.
        for a,b in zip(xs,xs[1:]):
            j = starts[((starts-.5)/scale>a) & ((starts-.5)/scale<=b)][None,:]
            for c,d in zip(ys,ys[1:]):
                m = ends[(ends/scale>c) & (ends/scale<=d)][:,None]
                actual = ((1/(m-j+.5)+1/(m+j-.5))/np.pi).sum()/np.sqrt(m.size*j.size)
                max_error = max(max_error, abs(actual-target(a,b,c,d)))
        errors[N] = float(max_error)
    assert errors[1280] < errors[320] < errors[80] and errors[1280] < 6e-4
    alpha = .81
    def squared_kernel_integral(x):
        return quad(lambda y: ((1/(y-x)+1/(y+x))/np.pi)**2,1,np.inf,epsabs=1e-12)[0]
    direct = quad(squared_kernel_integral,0,alpha)[0]
    radial = quad(lambda x: (1/(1-x)+1/(1+x)+(np.log1p(x)-np.log1p(-x))/x)/np.pi**2,0,alpha)[0]
    assert abs(direct-radial)<1e-12
    return {"maximum_packet_matrix_errors_by_radial_size":errors,"integral_of_squared_kernel":direct,
            "difference_from_reduced_trace_formula":float(abs(direct-radial))}


if __name__ == "__main__":
    print(json.dumps({"fock":finite_fock_check(), "radial":kernel_checks()},indent=2))
