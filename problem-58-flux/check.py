"""Local diagnostic for signs in the scalar and curl tests. Standard Python 3."""
from math import cos, pi, exp, fsum, sqrt

def quadrature(lo, hi, n):
    for i in range(n):
        z = cos(pi*(i+.75)/(n+.5))
        for _ in range(10):
            p, q = 1., z
            for k in range(2, n+1):
                p, q = q, ((2*k-1)*z*q-(k-1)*p)/k
            d = n*(p-z*q)/(1-z*z)
            z -= q/d
        yield (lo+hi+(hi-lo)*z)/2, (hi-lo)/((1-z*z)*d*d)

def bump(x, lo, hi):
    k = 2/(hi-lo)
    z = k*(x-(lo+hi)/2)
    b = 1-z*z
    return b**3, -6*z*b*b*k, 6*(5*z*z-1)*b*k*k

def samples(n):
    # Exact stationary field u=(e^y,1,x+y*e^y), p=-5.5, independent of z.
    # Integrate per unit length in periodic z. Change x to w=x+y*e^y.
    for y, dy in quadrature(-.18,.18,n):
        Y, Y1, Y2 = bump(y,-.18,.18)
        v = exp(y)
        wy, wyy = (1+y)*v, (2+y)*v
        assert abs(v + wy - wyy) < 1e-13
        cuts = [.4, sqrt(6-v*v), sqrt(8-v*v), 2.91]
        for part in range(3):
            for w, dw in quadrature(*cuts[part:part+2], n):
                W, W1, W2 = bump(w,.4,2.91)
                chi, cx, cy = Y*W, Y*W1, Y1*W+Y*W1*wy
                lap = Y*W2*(1+wy**2) + Y2*W + 2*Y1*W1*wy + Y*W1*wyy
                h = 5-(v*v+w*w)/2
                hx, hy = -w, -v*v-w*wy
                assert h > 0
                g = max(0,min(h-1,1))
                f = h-max(h-1,0)**2/2+max(h-2,0)**2/2
                G = h-f
                band = float(part==1)
                omega2 = wy*wy+1+v*v
                mu = band*(hx*hx+hy*hy)
                adv = v*cx+cy
                # (4) with test chi*g(h) retains two boundary terms.
                global_local = chi*(mu-g*omega2)+g*(hx*cx+hy*cy)-G*adv
                # (5) with adjoint on chi
                scalar = chi*((1-g)*omega2+mu) + f*(lap+adv)
                # (7) with compact weight chi in place of eta
                curl = -v*(cx*hy-cy*hx)*band
                lamb = ((w-v)*hx+(w*wy+v*v)*hy)*band
                vector = chi*mu - curl + chi*lamb
                yield tuple(dw*dy*a for a in (global_local,scalar,vector,
                                               chi*mu,f*adv,curl,chi*lamb))

def run(n):
    vals = tuple(map(fsum,zip(*samples(n))))
    assert max(abs(x) for x in vals[:3]) < 2e-10
    assert min(abs(x) for x in vals[3:]) > .001
    print("order", n, "three localized residuals < 2e-10")
    print("mass, drift, curl, cross", *(format(x,'.8f') for x in vals[3:]))
    return vals

if __name__ == "__main__":
    a, b = run(16), run(32)
    assert max(abs(x-y) for x,y in zip(a,b)) < 2e-10
    print("Omitting either drift or curl fails by > 0.001")
    print("This local solution does not have the decay of Problem 58.")
