"""Rational tests of the local identities. No numerical small-energy subtraction."""
from fractions import Fraction as Q
from math import comb
from random import Random

rng = Random(715257)


def randomq():
    return Q(rng.randrange(-29,30), rng.randrange(1,17))


def jet(u0, u1, potential):
    # Ordinary derivatives directly from u''=Q u, then square by Leibniz.
    u = [u0,u1]
    for k in range(5):
        u.append(sum(comb(k,j)*potential[j]*u[k-j] for j in range(k+1)))
    return [sum(comb(k,j)*u[j]*u[k-j] for j in range(k+1)) for k in range(7)]


def at_shell():
    r = Q(rng.randrange(1,55),56)
    vl = [randomq() for _ in range(5)]
    vr = [vl[0], vl[1]+Q(rng.randrange(1,80),15)] + [randomq() for _ in range(3)]
    left, right = [[Q(0) for _ in range(7)] for j in range(2)]
    truth_l = truth_e = 0
    for n in range(2,11):
        a, energy, u0, u1 = [randomq() for _ in range(4)]
        ell = n*(n-1)
        truth_l += a*ell*u0**2
        truth_e += a*energy*u0**2
        for v, target in [(vl,left),(vr,right)]:
            derivs = [v[k]+(-1)**k*[1,2,6,24,120][k]*ell/r**(2+k)
                      for k in range(5)]
            derivs[0] -= energy
            for i,f in enumerate(jet(u0,u1,derivs)):
                target[i] += a*f
    jump = [x-y for x,y in zip(right,left)]
    assert jump[:3] == [0,0,0]
    _,j1,j2,j3,j4 = [x-y for x,y in zip(vr,vl)]
    f,g,k,l = left[:4]
    z = (jump[5]-10*j1*k-8*j2*g-2*j3*f)/(8*j1)
    h = (80*j1*(l/4-vl[1]*f/2)+8*j2*z+28*(vr[1]**2-vl[1]**2)*f
         +18*j2*k+10*j3*g+2*j4*f-jump[6])*r**3/(32*j1)
    assert h == truth_l and vl[0]*f+h/r**2-z == truth_e


def check_basis():
    # compact polynomial on [0,1] with integral against r^2 equal to zero
    p = {2: Q(1), 3: Q(-2), 4: Q(1)}
    def moment(v,j):
        return sum(c/(i+1+j) for i,c in v.items())
    unbalanced = {i:c*i*(i+1)/2 for i,c in p.items()}
    assert moment(unbalanced,2) == 3*moment(p,2) != 0
    q = dict(p)
    for i,c in p.items():
        q[i+1] = q.get(i+1,0)-c*moment(p,2)/moment(p,3)
    b = {i:c*i*(i+1)/2 for i,c in q.items()}
    assert q[2] and moment(q,2) == moment(b,0) == moment(b,2) == 0
    for j in range(1,51):
        r = Q(j,51)
        potential = -2*sum(c*(r**i/(i+1)+(1-r**i)/i) for i,c in b.items())
        assert potential == sum(c*r**i for i,c in q.items())


if __name__ == "__main__":
    for _ in range(128):
        at_shell()
    print("128/128 exact energy and angular recoveries from independently generated left/right jets")
    check_basis()
    print("Unbalanced moment factor 3 exact, both charge constraints exact and 50/50 potential comparisons passed")
    # Power counting for N=k^9
    assert 9-3*3 == 3-3*1 == 3+3-6 == 0
    assert Q(6+1,9) < 1
    print("Scale powers verified. Tests do not certify the asymptotic theorem.")

