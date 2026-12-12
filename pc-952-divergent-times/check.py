"""Exact diagnostic calculations, separate from the analytical argument."""
from fractions import Fraction as Q
from itertools import product


def schedule():
    # delta[j-1]/delta[j] = 2**(j+1), L[j]=(j+1)**2.
    # log 2 >= 2/3 by integrating the tangent to 1/x at 3/2.
    base = 8
    t = Q(0)
    delta = [Q(1)]
    j = 0
    while t < 1:
        j += 1
        delta.append(delta[-1]/2**(j+1))
        if j >= base:
            t += Q(2*j,3*(j+1)**2)
    last = j
    d = 4*delta[last]
    for j in range(last,base-1,-1):
        assert d == 4*delta[j]
        exit_distance = (d+2*delta[j])*2**j
        assert exit_distance == 3*delta[j-1]
        assert exit_distance+4*delta[j]/3 <= 4*delta[base-1]
        assert delta[j-1]+4*delta[j]/3 <= 4*delta[j-1]/3
        d = exit_distance+delta[j-1]
    print('horizon 1, base',base,'last',last,'pieces',last-base+1,'error cap',d)


def identity():
    # On a 2pi-periodic test torus: u=(u1 sin z+u2 cos z,0,V).
    # a=(a1 sin z+a2 cos z,0,C) with arbitrary horizontal time derivative.
    # Differentiate half the squared distance under NS and compare to (4)'s input.
    def dot(x,y):
        return (x[0]*y[0]+x[1]*y[1])*Q(1,2)
    def deriv(u):
        return -u[1],u[0]
    def diff(u,v):
        return tuple(x-y for x,y in zip(u,v))
    vectors = list(product(range(-1,2),repeat=2))
    count = 0
    for u,a,at in product(vectors,repeat=3):
        for V,C,nu in product((-1,1),(-2,1),(Q(0),Q(2,7))):
            w = diff(u,a)
            ut = tuple(-V*z-nu*b for z,b in zip(deriv(u),u))
            residual = tuple(b+C*z+nu*p for b,z,p in zip(at,deriv(a),a))
            actual = dot(w,diff(ut,at))
            comparison = -nu*dot(deriv(w),deriv(w))-(V-C)*dot(w,deriv(a))-dot(w,residual)
            assert actual == comparison
            count += 1
    print('time derivative and viscosity signs:',count,'exact comparisons')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    schedule()
    identity()
