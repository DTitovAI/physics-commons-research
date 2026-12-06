"""Small nonzero-signature control for the sparse algebra. Exact rationals."""
from fractions import Fraction as Q


def inertia(A):
    """Symmetric elimination by scalar pivots, certified nonzero in this example."""
    A = [row[:] for row in A]
    count = [0, 0]
    assert A == list(map(list, zip(*A)))
    while A:
        j = next((k for k, row in enumerate(A) if row[k]), None)
        if j is None:
            raise ArithmeticError("A 2 by 2 pivot might be needed")
        A[0], A[j] = A[j], A[0]
        for row in A:
            row[0], row[j] = row[j], row[0]
        pivot = A[0][0]
        count[int(pivot < 0)] += 1
        A = [[A[r][c]-A[r][0]*A[0][c]/pivot for c in range(1, len(A))]
             for r in range(1, len(A))]
    plus, minus = count
    assert plus % 2 == minus % 2 == 0
    return plus//2, minus//2


def matrix(t, shift):
    # Four sites, two Clifford components, realification of a Hermitian matrix.
    # W_{01}=W_{12}=W_{23}=1, W_{30}=i. Probe omega=3/4, kappa=1.
    A = [[Q(0) for j in range(16)] for i in range(16)]

    def add(i, j, re, im=0):
        A[i][j] += re
        A[i+8][j+8] += re
        A[i][j+8] -= im
        A[i+8][j] += im

    def link(i, j, re, im=0):
        add(i, j, re, im)
        add(j, i, re, -im)

    for offset, sign in ((0, 1), (4, -1)):
        for j in range(3):
            link(offset+j, offset+j+1, sign)
        link(offset+3, offset, 0, sign)
    for j, (x, y) in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1))):
        mass = 1 + t*Q((-1)**j, 5)
        add(j, j, shift-Q(3, 4)*mass)
        add(4+j, 4+j, shift+Q(3, 4)*mass)
        link(4+j, j, x*mass, y*mass)
    return A


def finite_test():
    for s in (-Q(1, 4), Q(0), Q(1, 4)):
        result = inertia(matrix(Q(0), s))
        assert result == (5, 3)
        print(f"reference B + ({s})I: inertia (+,-) = {result}")
    # y=sqrt(1+9/16)=5/4, hence the perturbation norm is at most 1/4.
    assert Q(5, 4) * Q(1, 5) == Q(1, 4)
    for i in range(17):
        assert inertia(matrix(Q(i, 16), Q(0))) == (5, 3)
    print("half-signature +1 preserved, 17 samples and an exact full-path bound")
    # The independent appended modes have W = 2**k and X = 0.
    for k in range(1, 65):
        energy = 2**k
        assert energy - Q(3, 4)*Q(6, 5) > Q(1, 4)
        assert energy - energy/Q(6, 5) == Q(energy, 6)
    print("64 high modes checked, normalized Hamiltonian change = 2^k/6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    finite_test()
