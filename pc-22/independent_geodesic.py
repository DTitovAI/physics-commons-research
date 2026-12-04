"""Numerical cross-check by unit-speed geodesic flow in normal-angle coordinates.

This diagnostic is independent of the action quadrature and of its rational
polynomial. The rigorous enclosure is in certify_geodesic.py.
"""
import json
from math import pi,sin,cos,asin,sqrt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def orbit(a,b):
    def rhs(t,state):
        theta,beta,phi=state
        c=cos(theta)
        rho=(1-2*a*c**3)*sin(theta)
        rad=1+6*a*c-8*a*c**3
        return cos(beta)/rad,-c*sin(beta)/rho,sin(beta)/rho
    def equator(t,state):
        return state[0]-pi/2
    equator.direction=1
    res=solve_ivp(rhs,(0,8),[pi/2,asin(b),0],rtol=4e-13,atol=5e-15,
                  events=equator,method='DOP853',max_step=.09)
    i=next(i for i,t in enumerate(res.t_events[0]) if t>1)
    return res.t_events[0][i],res.y_events[0][i,2]


def find(a):
    b=brentq(lambda x:orbit(a,x)[1]-2*pi,.53,.65,xtol=1e-13)
    length,azimuth=orbit(a,b)
    return dict(a=a,clairaut=b,radial_amplitude_squared=1-b*b,
                normalized_length=length/(2*pi),azimuthal_turn=azimuth/(2*pi))


if __name__=='__main__':
    out=[find(a) for a in (1/8,1/4)]
    assert .99828587917<out[0]['normalized_length']<.99828587923
    print(json.dumps(out))
