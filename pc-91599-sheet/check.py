"""Rational checks on the second-order expansion in Sections 3-5."""
from fractions import Fraction as F

def gaussian(j):
    if j % 2:
        return 0
    v = 1
    for k in range(j-1, 0, -2):
        v *= k
    return v

def test(A, B):
    assert A*A+B*B == 1
    M = [gaussian(i)*A*A+2*gaussian(i+1)*A*B+gaussian(i+2)*B*B
         for i in range(5)]
    assert M == [1, 2*A*B, 1+2*B*B, 6*A*B, 3+12*B*B]
    # Multiply the proposed pressure polynomial by twice its denominator.
    Q = F(1,2)+2*B**2-B**4-4*A**4*B**2
    poly = [F(1,2)+B**2, 2*A**3*B, Q]
    assert Q <= F(3,2)
    for j in range(3):
        fac = [1, 1, F(1,2)]
        assert 2*sum(poly[j-i]*fac[i]*M[i] for i in range(j+1)) == fac[j]*M[j+2]
    # Remainder of the square completion at the lower edge.
    assert poly[1]-2*A*B == -2*A*B**3
    assert Q-(A**2-F(1,2)) == B**2*(3-B**2-4*A**4)
    if A*B == 0:
        assert Q == poly[0]

def main():
    points = set()
    for j in range(-128,129):
        v = F(j, 64)
        a, b = (1-v*v)/(1+v*v), 2*v/(1+v*v)
        points.update([(a,b),(-a,-b)])
    for a,b in points:
        test(a,b)
    print("Rational unit vectors and moment quotients checked:",len(points))
    for j in range(50,201):
        k = F(j,100)
        x = k-1
        assert k*(k-1/k)**2 == 4*x*x+x**4/k
    print("Exact dispersion identity at 151 wavenumbers.")
    assert F(1,8)*F(3,2)**3 == F(27,64)
    assert F(1,8)*F(1,2)**3 == F(1,64)
    print("Fixed coefficients divided by viscosity: 1/64 and 27/64.")
    print("Lower-envelope coefficient divided by viscosity: -1/64.")
    print("Only local algebra is tested. Uniform errors are proved analytically.")

if __name__ == "__main__":
    main()
