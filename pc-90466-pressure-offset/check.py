"""Rational regression checks for PC-90466, not a PDE solver."""
from fractions import Fraction as Q
from itertools import product
if not __debug__:
    raise RuntimeError("Assertions required")
trials = 0
# Work with prescribed jets of the remainder at one point. Independent
# rational squares allow exact roots for r,H,X,R. A is a formal parameter.
for sr,sh,sx,sR,j in product([Q(1,11),Q(1,107)],[Q(4),Q(12)],
                            [Q(1,41),Q(3,4),Q(5)],[Q(9,10),Q(6,5)],range(-3,4)):
    A = Q(13,2)
    r,H,X,R = sr**2,sh**2,sx**2,sR**2
    x = r*X
    d = r*H*Q(7,9)
    h = x+d
    # w=A^2*x/H^3*(1+U/H), x=rX, t=sqrt(rH)*u
    U = H*(R-1)
    ux,uxx,ut = Q(j,4),Q(1-j,3),Q(j*j-3,5)
    scale = A*A/H**3
    rootw = A*sr*sx*sR/sh**3
    assert rootw**2 == scale*x*(1+U/H)
    wx = scale*(R+x*ux/(H*r))
    wxx = scale*(2*ux/(H*r)+x*uxx/(H*r*r))
    wt = scale*x*ut/(H*sr*sh)
    left = (h*wxx-wx-wt/rootw)/scale
    D = X/H + d/(r*H)
    right = D*(X*uxx+2*ux)-R-X*ux/H-sx*ut/(A*sR)
    assert left==right
    # Test the residual cancellation where the derivatives solve (6).
    q = A*sR/sx*(D*(X*uxx+2*ux)-R-X*ux/H)
    assert h*wxx-wx == scale*x*q/(H*sr*sh*rootw)
    trials += 1
print("Exact scaled residual and evolution tests:",trials)
# P=3 log X+3 b(s), s=-u/sqrt X. A general pointwise jet of b.
for s,X,f,fp in product([Q(0),Q(1,9),Q(3)], [Q(2),Q(1,8)],
                        [Q(1),Q(1,3)], [Q(-2),Q(5)]):
    ds = -s/(2*X)
    dds = 3*s/(4*X*X)
    px = 3/X+3*f*ds
    pxx = -3/X**2+3*fp*ds**2+3*f*dds
    n = 1-s*f/2
    En = -s*(f+s*fp)/2
    assert X*pxx+2*px == 3*(n-En/2)/X
print("Profile chain rule: OK")
# On X^m, the six-dimensional radial Laplacian of |y|^(4m)
# has coefficient 4m(4m+4). Check the time change at the same time.
for m in range(-8,9):
    assert Q(3,96)*4*m*(4*m+4) == Q(1,2)*(m*(m-1)+2*m)
print("Radial heat and time factors: OK")
# Interior tent corner must be concave and the two endpoint slopes
# give the left and right averages with opposite signs.
for den in [2,3,11,1009]:
    e=Q(1,den)
    a,b=1/e,-1/(1-e)
    assert b-a<0 and e*a==-(1-e)*b==1
print("Tent signs and weights: OK")
# Verify the pressure-peak geometric identity including the opening side.
for x,clear,extra in product([Q(1,3),Q(1),Q(7)],[Q(1,8),Q(1)],[Q(0),Q(1,7)]):
    d=clear+extra
    assert (x+d)**2-4*clear*x == (x-d)**2+4*x*extra
print("Peak localization factor: OK")
