"""Certify the full load-axis stability diagram of the frozen homogeneous contact law.

The independent variable for the sweep is the contact fraction at equilibrium.
Only the determinant, trace and third jet of the continuous equations are used.
"""
from fractions import Fraction
import json
from flint import arb, arb_series, ctx
from cycles import J, a, K, gam, b, m

ctx.prec = 192
D, phi, solvent = arb('0.089'), arb('0.470'), arb('0.006')


def ball(r):
    return arb(r.numerator) / r.denominator


def weight(f):
    p = f/J
    return (1-p)**3 + arb('1.05')*p*(1-p)**2 + p**3


def load(f):
    return m*(-f.log())**(-1/b)


def scaled_trace(f):
    """gamma * (J-f)^2 * trace, continuous at the jamming limit."""
    d = J-f
    j = phi+D*d
    E = solvent*(j/D)**2
    return -gam*E/K + (load(f)*d**2/E+a*weight(f))*d*(2*b*(-f.log())*f*phi/j-d)


def certify_segment(left,right,sign,derivative=False):
    x = ball(left).union(ball(right))
    v = scaled_trace(arb_series([x,1],prec=2))[1] if derivative else scaled_trace(x)
    if sign*v>0:
        return 1
    assert right-left > Fraction(1,10**12), (left,right,v)
    mid = (left+right)/2
    return (certify_segment(left,mid,sign,derivative)
            + certify_segment(mid,right,sign,derivative))


def derivatives_along(f,xx,yy):
    """Third-order directional jets after rotation of the linear part."""
    d = J-f
    j = phi+D*d
    eta = solvent*(j/(D*d))**2
    g = load(f)/eta
    relax = (g+a*weight(f))/gam
    omega = (relax*eta/K).sqrt()
    A = -eta/K
    B = -g*eta*2*phi/(j*d*K)
    u = arb_series([0,1],prec=4)
    gr = g+xx*u
    fr = f-(omega*yy+A*xx)*u/B
    gap = D*(J-fr)
    er = solvent*((phi+gap)/gap)**2
    stress = gr*er
    F = (load(f)-stress)/K
    G = (gr+a*weight(fr))/gam*((-(m/stress)**b).exp()-fr)
    return F,-(A*F+B*G)/omega,omega


def lyapunov(f):
    # Directional polarization reconstructs the mixed partials.
    u,v,w = derivatives_along(f,1,0)
    t,s,_ = derivatives_along(f,0,1)
    p,q,_ = derivatives_along(f,1,1)
    r,k,_ = derivatives_along(f,1,-1)
    Pxx,Pyy,Qxx,Qyy = 2*u[2],2*t[2],2*v[2],2*s[2]
    Pxy,Qxy = (p[2]-r[2])/2,(q[2]-k[2])/2
    Pxxx,Pxyy = 6*u[3],p[3]+r[3]-2*u[3]
    Qxxy,Qyyy = q[3]-k[3]-2*s[3],6*s[3]
    cubic = Pxxx+Pxyy+Qxxy+Qyyy
    quadratic = Pxy*(Pxx+Pyy)-Qxy*(Qxx+Qyy)-Pxx*Qxx+Pyy*Qyy
    return (cubic/w+quadratic/w**2)/8,w


def main():
    F = Fraction
    # f*(-log f) increases on (0,0.01]. The positive multiplier in the
    # second term of the scaled trace makes this endpoint estimate sufficient.
    e = ball(F(1,100))
    assert 2*b*(-e.log())*e < J-e
    cells = []
    for l,r,sign,der in [
        ('0.01','0.27',-1,False),('0.27','0.28',1,True),
        ('0.28','0.72',1,False),('0.72','0.74',-1,True),
        ('0.74','76/89',-1,False)
    ]:
        cells.append(certify_segment(F(l),F(r),sign,der))
    events = []
    for left,right,sgn in [('0.27389086443422284806562','0.27389086443422284806563',1),
                           ('0.72964149757929435449116','0.72964149757929435449117',-1)]:
        lo,hi = arb(left),arb(right)
        assert -sgn*scaled_trace(lo)>0 and sgn*scaled_trace(hi)>0
        x = lo.union(hi)
        l1,w = lyapunov(x)
        assert l1>0 or l1<0
        events.append(dict(f=[left,right],stress_Pa=str(load(x)),
                           rad_per_s=str(w),first_lyapunov=str(l1)))
    print(json.dumps(dict(certified_cells=cells,events=events)))


if __name__=='__main__':
    main()
