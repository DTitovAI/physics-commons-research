"""Rational checks on compatibility and on the two nonzero integral kernels."""
from fractions import Fraction as F

def det(x,y):
    return x[0]*y[1]-y[0]*x[1]

def scale(a,v):
    return tuple(a*t for t in v)

def run():
    l, m = F(94,100), F(-106,100)
    count = 0
    for i in range(-12,13):
        w = F(1)+F(i,300)
        for j in range(-12,13):
            z = F(-1)+F(j,300)
            R = 1/(w-z)
            p = R*(w*w+2*z*z)
            pw, pz = R*(2*w-p), R*(4*z+p)
            uw, uz = (-R**2, pw), (R**2, pz)
            uww, uzz = (2*R**3,2*R*(1-pw)), (2*R**3,2*R*(2+pz))
            q = R*(z*w*w+2*w*z*z)
            qw = (-z*R**2, R*(2*w*z+2*z*z-q))
            qz = (w*R**2, R*(w*w+4*w*z+q))
            assert qw == scale(z, uw) and qz == scale(w, uz)
            assert det(uw,uz) == -(2*w+4*z)*R**3 != 0
            assert det(uw,uww) == -2*R**3
            assert det(uz,uzz) == 4*R**3
            r1, r2 = (w-m)*R, (l-z)*R
            s1, s2 = z*r1, w*r2
            # Integrals of K_12 and K_21 on the active label intervals.
            b12 = (l-m)/(l-z)-1
            b21 = (l-m)/(w-m)-1
            assert r1 == 1+b12*r2 and r2 == 1+b21*r1
            assert s1 == m+b12*s2 and s2 == l+b21*s1
            count += 1
    delta = max((l-m)/(l-F(-94,100))-1, 1-(l-m)/(F(106,100)-m))
    assert delta == F(3,47) < F(1,4)
    print("Rational two-family checks:",count)
    print("Absolute kernel row-sum bound:",delta)
    print("Lower slope factor:",(1-2*delta)/(1-delta))
    print("Both curvature determinants, flux derivatives and four resolutions agree.")

if __name__ == "__main__":
    run()
