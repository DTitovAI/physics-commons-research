"""Explicit controlled-Pauli parity instrument and flat projector spectra (NumPy)."""

from itertools import product
import numpy as np


def kron(*factors):
    result = np.ones((1, 1))
    for factor in factors:
        result = np.kron(result, factor)
    return result


def spectrum(projector, left, right):
    # (output A, output B, input A, input B) -> (A output/input, B output/input)
    matrix = projector.reshape(left, right, left, right).transpose(0, 2, 1, 3)
    values = np.linalg.svd(matrix.reshape(left**2, right**2), compute_uv=False)
    values = values[values > 1e-10]
    return values / np.linalg.norm(values)


def main():
    unit = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    # Two crossing generators, one local generator on side A. A has two qubits.
    generators = [kron(x, unit, x), kron(z, unit, z), kron(unit, z, unit)]
    for signs in product((-1, 1), repeat=3):
        projector = np.eye(8)
        for sign, g in zip(signs, generators):
            projector = projector @ (np.eye(8) + sign*g)/2
        assert np.allclose(projector @ projector, projector)
        assert np.allclose(spectrum(projector, 4, 2), [0.5]*4)

    # One parity extracted using a Bell link with a hidden Z phase with probability p.
    # Compute its Choi output on local Bell inputs directly from the four X readouts.
    g = kron(z, z)
    dimension = 4
    p = 0.23
    ideal = np.zeros((2, 16, 16))
    actual = np.zeros_like(ideal)
    for bits in product((0, 1), repeat=2):
        syndrome = bits[0] ^ bits[1]
        for phase in (0, 1):
            kraus = (np.eye(dimension) + (-1)**(syndrome ^ phase)*g) / np.sqrt(8)
            vec = kraus.reshape(-1) / np.sqrt(dimension)
            block = np.outer(vec, vec)
            if not phase:
                ideal[syndrome] += block
            actual[syndrome] += (p if phase else 1 - p)*block
    distance = sum(np.abs(np.linalg.eigvalsh(b)).sum() for b in actual-ideal) / 2
    assert np.isclose(np.trace(actual, axis1=1, axis2=2).sum(), 1)
    assert np.isclose(distance, p)
    print("eight projectors have four equal Schmidt coefficients")
    print(f"explicit noisy parity readout: reference-output trace distance {distance:.8f}")


if __name__ == "__main__":
    main()
