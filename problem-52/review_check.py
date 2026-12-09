"""Check the finite-charge illustration from Tables 14 and 16 of Friesecke and Goddard."""
from fractions import Fraction


def main():
    c = Fraction(2455271, 279936)
    gap = Fraction(1, 8) - Fraction(1, 18)
    assert gap == Fraction(5, 72)

    def margin(z, scale):
        neighbors = (-4 + gap) * z**2
        determinant_energy = 2 * scale**2 - 4 * z * scale + c * scale
        return neighbors - 2 * determinant_energy

    def optimized(z):
        return margin(z, z - c / 4)

    assert margin(252, 252) < 0 < margin(253, 253)
    assert optimized(251) < 0 and optimized(252) > Fraction(873, 100)
    assert 2 * gap * 252 - 2 * c > 0
    assert optimized(402) > Fraction(418998, 100)
    print("Ten-electron sufficient integer charges: 253 unscaled, 252 optimized.")
    print("Exact optimized margins at Z=252 and Z=402:", optimized(252), optimized(402))


if __name__ == "__main__":
    main()
