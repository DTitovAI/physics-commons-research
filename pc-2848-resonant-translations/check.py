"""Finite Fourier checks for the graph and the one-resonance limit. No dependencies."""
from math import sqrt, cos, sin, fsum

def dot(a, b):
    return fsum(x*y for x, y in zip(a, b))

def add(a, b, c=1):
    return tuple(x+c*y for x, y in zip(a, b))

def norm(a):
    return sqrt(dot(a, a))

def vecsum(vectors):
    return tuple(map(fsum, zip(*vectors)))

k = (1, -1, 0)
modes = [(k, 1., .1), ((2, -2, 0), -.2, .4),
         ((0, 1, 0), .7, -.1), ((1, 1, -1), .9, -.3),
         ((-2, 1, 1), -.5, .6), ((-7, -3, 7), .13, .5)]
x = (.3, -.15, .2)
p = (1.5, -.4, .7)
z = (.2, -.5, .9)
zero = (0.,)*3
def calc(q, x):
    A, B, V, gradient, dA, dB = [], [], [], [], [], []
    for m, c, phi in modes:
        angle = dot(m, x)+phi
        w = dot(m, q)
        v, dv = c*cos(angle), -c*sin(angle)
        A.append(add(zero, m, v/w))
        B.append(add(zero, m, -dv/(w*w)))
        V.append(v)
        gradient.append(add(zero, m, dv))
        dA.append(add(zero, m, w*(dv/w)))
        dB.append(add(zero, m, w*(v/(w*w))))
    return fsum(V), vecsum(A), vecsum(B), vecsum(gradient), vecsum(dA), vecsum(dB)

def trial(t):
    # q approaches q0=(1,1,sqrt(2)), with one primitive relation k.
    Uprime = fsum(-ell*c*sin(dot(m,x)+phi)
                  for ell,(m,c,phi) in enumerate(modes[:2], 1))
    target = add(zero, k, -t*Uprime)
    errors = []
    for j in [12,16,20,24]:
        q = (1.+sqrt(3)*2**(-j),1.,sqrt(2))
        delta = dot(k,q)
        y = add(x,k,t*delta/dot(k,k))
        v, A, B, grad, dA, dB = calc(q,x)
        vy, Ay, _, _, _, _ = calc(q,y)
        assert abs(dot(q,A)-v) < 2.e-8
        assert norm(add(dA,grad,-1)) < 1.e-10
        assert norm(add(dB,A,-1)) < 1.e-8
        shift = add(A,Ay,-1)
        for eps in [-1.3,.6]:
            P = add(p,A,eps)
            assert norm(add(add(p,dB,eps),P,-1)) < 1.e-7
            assert norm(add(add(p,grad,-eps),add(p,dA,-eps),-1)) < 1.e-9
            assert abs(dot(q,p)+eps*v-dot(q,add(p,shift,eps))-eps*vy)<5.e-8
            # Invert the cyclic change at a moderate denominator.
            if j==12:
                Z = add(z,B,eps)
                assert norm(add(add(Z,B,-eps),z,-1))<1.e-8
        errors.append(norm(add(shift,target,-1)))
    assert all(b < a/8 for a,b in zip(errors,errors[1:]))
    assert errors[-1] < 1.e-5
    print('t =', t, 'shift error at j = 12,16,20,24', *(format(e,'.2e') for e in errors))

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('requires assertions')
    for t in [-1.7,.5,1.4]:
        trial(t)
    print('PASS finite Fourier identities and signed limits. The general proof is analytic.')
