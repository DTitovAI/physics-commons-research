"""Ball bounds for the continuous fixed point and the scale used in the existence proof."""
import json
from flint import arb, ctx
ctx.prec=160

J=arb(76)/89
a=arb(425)/1000
K=arb(21)/80
gam=arb(3213)/32000
b=arb(94)/100
m=arb(51)/10


def fixed(S):
    v=(m/S)**b
    f=(-v).exp()
    j=arb(546)/1000-arb(89)*f/1000
    gap=j-arb(47)/100
    eta=arb(6)/1000*(j/gap)**2
    eta_prime=2*eta*arb('0.089')*arb('0.470')/(j*gap)
    g=S/eta
    p=f/J
    q=(1-p)**3+3*arb('0.350')*p*(1-p)**2+p**3
    relaxation=(g+a*q)/gam
    trace=-eta/K+relaxation*(b*v*f/S*g*eta_prime-1)
    det=relaxation*eta/K
    assert trace>0 and det>0
    return dict(load=str(S),f=str(f),g=str(g),trace=str(trace),determinant=str(det))


if __name__=='__main__':
    critical=m/((-J.log())**(1/b))
    assert critical>35 and critical<38
    print(json.dumps({'flowing_equilibrium_load_ceiling_Pa':str(critical),
                      'fixed_points':[fixed(arb(i)/10**6) for i in (4774644,7161965)]}))
