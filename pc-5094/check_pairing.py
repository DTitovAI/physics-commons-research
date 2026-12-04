"""Compare the weak form of Zhou (6.12) with the square-completed expression on test sections."""
import numpy as np
import sympy as s


def geometric_fields():
    x, z = s.symbols("x z", positive=True)
    y = 3*(1-z)/(3+z)
    d = z*(1-z)/(3+z)
    D = (3-6*z-z**2)/(3+z)
    sigma, delta, xi = y*(1+z*x*x), 1+d*x*x, 1+d
    A = sigma/(delta*(1-x*x))
    B = (y*(1+z))**2*delta*(1-x*x)/(xi**2*sigma)
    h_phi = -2*y**2*s.sqrt(z)*(1+z)*delta*(1-x*x)/(xi*sigma**2)
    f = -s.log(1+z*x*x)
    g = s.diff(f,x)/s.sqrt(A)
    h2 = h_phi/s.sqrt(B)
    curvature = -s.diff(B,x,2)/(2*s.factor(A*B))
    div = s.diff(s.diff(f,x)/A,x)
    spin = s.diff(B,x)/(2*B*s.sqrt(A))
    return s.lambdify((x,z), [A,B,spin,f,g,h2,curvature,div,D/sigma], "numpy", cse=True)


def pairing(mesh, z, n, mode, geometry):
    # Compact support in |cos(theta)| < cutoff avoids polar coordinate issues.
    x, weight = np.polynomial.legendre.leggauss(mesh)
    cutoff = 0.87
    x, weight = x[:,None]*cutoff, weight*cutoff
    phi = np.arange(16)[None,:]*2*np.pi/16
    A,B,spin,f,g,h2,K,div,inv_gamma = geometry(x,z)
    bump = np.exp(-1/(1-(x/cutoff)**2))
    bump_x = -2*x*bump/(cutoff**2*(1-(x/cutoff)**2)**2)
    cs,sn = np.cos(mode*phi), np.sin(mode*phi)
    u, v = (1+0.2*x)*bump*cs, (0.6-0.2*x)*bump*sn
    u1 = (0.2*bump+(1+0.2*x)*bump_x)*cs/np.sqrt(A)
    v1 = (-0.2*bump+(0.6-0.2*x)*bump_x)*sn/np.sqrt(A)
    u2 = -mode*(1+0.2*x)*bump*sn/np.sqrt(B)-2*spin*v
    v2 = mode*(0.6-0.2*x)*bump*cs/np.sqrt(B)+2*spin*u
    p, Q = n+0.5, g*g+h2*h2
    norm = 2*(u*u+v*v)
    # Raw weak form. Integrate only the rough Laplacian by parts.
    expf = np.exp(p*f)
    up, vp, um, vm = expf*u, expf*v, u/expf, v/expf
    up1,vp1 = expf*(u1+p*g*u), expf*(v1+p*g*v)
    um1,vm1 = (u1-p*g*u)/expf, (v1-p*g*v)/expf
    up2,vp2 = expf*u2, expf*v2
    gradient = 2*(up1*um1+vp1*vm1+up2*(u2/expf)+vp2*(v2/expf))
    transport = 2*(2*n+1)*((g*up1+h2*up2)*um+(g*vp1+h2*vp2)*vm)
    mixed = 4*((g*vp2-h2*vp1)*um+(h2*up1-g*up2)*vm)
    potential = 4*K+n*(n+1)*(inv_gamma+h2*h2-Q)+n*div-2
    raw = gradient+transport+mixed+potential*2*(up*um+vp*vm)
    # Second calculation from the completed quadratic form.
    ux, vx = u1+2.5*g*u, v1+2.5*g*v
    modified_gradient = 2*(ux*ux+vx*vx+u2*u2+v2*v2)
    modified_mixed = 4*((g*v2-h2*vx)*u+(h2*ux-g*u2)*v)
    lower = (2+n*(n+1)*inv_gamma-6*g*g)*norm
    completed = modified_gradient+modified_mixed+Q*norm+lower
    # sqrt(det gamma) is independent of x. The same factor cancels in the quotient.
    def normalized(array):
        return (weight@np.mean(array,axis=1))/(weight@np.mean(norm,axis=1))
    return np.array([normalized(v) for v in (raw,completed,lower)])


if __name__ == "__main__":
    geometry = geometric_fields()
    for z in (0.125, 0.30, 0.46, 0.46410):
        for n in (1, 5, 16):
            for mode in (1, 3):
                coarse = pairing(100,z,n,mode,geometry)
                fine = pairing(160,z,n,mode,geometry)
                assert np.allclose(coarse,fine,atol=1e-9,rtol=1e-10)
                raw,completed,lower = fine
                assert abs(raw-completed) < 1e-9*max(1,abs(raw))
                assert raw >= lower >= 2*(1-2*z)/(1+z)
    print("24 nonaxisymmetric test sections, four rotations and two quadrature orders passed")
