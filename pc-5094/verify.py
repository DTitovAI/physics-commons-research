"""Exact checks of the section geometry, first-order tensor bound and energy identities."""
import sympy as s


def equal(left, right):
    assert s.factor(left-right) == 0, s.factor(left-right)


def horizon_geometry():
    # Set Lambda=1; write the diagonal metric in coordinates x=cos(theta), phi.
    z, x = s.symbols("z x", positive=True)
    y = 3*(1-z)/(3+z)
    d = z*(1-z)/(3+z)
    D = (3-6*z-z**2)/(3+z)
    sigma, delta, xi = y*(1+z*x*x), 1+d*x*x, 1+d
    gamma = sigma/D
    A = sigma/(delta*(1-x*x))
    B = (y*(1+z))**2*delta*(1-x*x)/(xi**2*sigma)
    area_squared = s.factor(A*B)
    assert not area_squared.has(x)
    g_x = -s.diff(gamma, x)/gamma
    h_phi = -2*y**2*s.sqrt(z)*(1+z)*delta*(1-x*x)/(xi*sigma**2)
    W = s.factor(g_x**2/A)
    Q = s.factor(W+h_phi**2/B)
    V = s.factor(s.diff(g_x/A, x))
    curvature = -s.diff(B, x, 2)/(2*area_squared)
    equal(4*curvature, 4+Q-2*V)
    equal(W, Q*z*x*x/(1+z*x*x))
    equal(Q, 4*z*(1-x*x)*(1+d*x*x)/(y*(1+z*x*x)**2))
    F = 1/gamma+h_phi**2/B
    equal(F-Q, 1/gamma-W)
    equal(F, 1+Q/2-V/2)
    equal(y-z,D)
    w = s.symbols("w")
    equal((1+z*w)**2-4*(1+z)*w*(1-w), (1-(2+z)*w)**2)
    equal(2-6*z/(1+z), 2*(1-2*z)/(1+z))
    print("Section metric, curvature, divergence, gradient norm, F and latitude square verified")


def tensor_identity():
    h = s.symbols("h0:2",real=True)
    g = s.symbols("g0:2",real=True)
    u,v = s.symbols("u v",real=True)
    tensor = s.Matrix([[u,v],[v,-u]])
    u_x, u_y, v_x, v_y = s.symbols("u_x u_y v_x v_y",real=True)
    deriv = [s.Matrix([[a,b],[b,-a]]) for a,b in [(u_x,v_x),(u_y,v_y)]]
    def first_order(matrices):
        div = [sum(matrices[j][i,j] for j in range(2)) for i in range(2)]
        return s.Matrix(2, 2, lambda i,j:
            -sum(h[k]*(matrices[i][j,k]+matrices[j][i,k]) for k in range(2))
            +h[i]*div[j]+h[j]*div[i])
    value = first_order(deriv)
    norm_sq = sum(item**2 for mat in deriv for item in mat)
    # The two surviving squares are the components of the derivative parallel to h.
    equal(4*sum(t*t for t in h)*norm_sq-sum(t*t for t in value),
          8*((h[0]*u_x+h[1]*u_y)**2+(h[0]*v_x+h[1]*v_y)**2))
    shifted = first_order([c*tensor for c in g])
    equal(sum(a*b for a,b in zip(shifted,tensor)), 0)
    print("First-order operator norm and vanishing radial contraction verified componentwise")


def energy_identity():
    n = s.symbols("n")
    p = n+s.Rational(1,2)
    W, Q, V, inv_gamma, Lambda = s.symbols("W Q V inv_gamma Lambda")
    # After conjugation the remaining drift is axial and divergence-free.
    geometry = 4*Lambda+Q-2*V
    potential = (geometry-2*Lambda+n*V-p*V+n*(n+1)*(inv_gamma-W)
                 -p**2*W+(2*n+1)*p*W)
    equal(potential, 2*Lambda+Q-s.Rational(5,2)*V+n*(n+1)*inv_gamma+W/4)
    # Shifting the gradient absorbs -5/2 div(g) and costs 25 W/4.
    equal(potential+s.Rational(5,2)*V-s.Rational(25,4)*W-Q,
          2*Lambda+n*(n+1)*inv_gamma-6*W)
    zmax = 2*s.sqrt(3)-3
    assert zmax < s.Rational(1,2)
    assert 2*(1-2*zmax)/(1+zmax) > 0
    print("Conjugation, both square completions and strict whole-branch bound verified")
    print("Branch endpoint (excluded):",zmax.evalf(16))
    print("Uniform lower bound / Lambda:",s.simplify(2*(1-2*zmax)/(1+zmax)))


if __name__ == "__main__":
    horizon_geometry()
    tensor_identity()
    energy_identity()
