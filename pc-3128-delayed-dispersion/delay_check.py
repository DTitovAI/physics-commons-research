"""Exact checks for finite.md and a polynomial moment control.
The proof of uniformity, the parabolic estimates and the conditional
path-law argument are in the manuscript. No gigantic grid is constructed.
"""
from fractions import Fraction as F
from math import prod
if not __debug__:
    raise SystemExit("Enable assertions")

pi0, pi1 = F(3), F(22,7)
eta, tau = F(1,128), F(1,2)
width = eta/2
height = F(1,32)
assert height*width/2 == F(1,16384) and 4*height**2/width == 1
# Check j=64. After using exp(x)>=max(x,x**2/2) for x>0, all
# adverse monomials in each inequality below decrease with j.
j=64
M=j**4
e=w=F(1,j**8)
D=F(1,j**2)
L=j**32
S=j**28
assert L*D*D==S and 2*F(1,M)+F(1,L) <= 3*D/j**2
assert 2*w < F(1,M) and 5*F(1,j**12)<w
assert (D-F(1,L))**2>F(2,L)
assert 2*D-F(2,L)>=D and j**16*D>128
good=1-8*M*w-8*D
assert good>F(998,1000)
gap_a=(1-3*D)**2/(4*(tau-eta))-1/(4*tau)
gap_b=1/(4*tau)-(1+3*D)**2/(4*(tau+eta/2))
assert min(gap_a,gap_b)>F(1,512)
assert 6400*j**2*4/(L*D)<F(1,2)
assert 4*16384*j**16*2*F(512,S)**2<e
k_noise=F(16,L*j**16) # 2 exp(-L/8) / sqrt L
sqrt_nu=F(1,L*j**16)
assert 2*pi1*(16*F(512,S)+4*F(3,2)*k_noise)<e
assert 4*pi1**2*sqrt_nu**2+(4*pi1+1)*F(3,2)*sqrt_nu<e
assert 1-pi1**2/16>0
ceiling=1-pi0**2/16+pi1**4/1024+64*e+2*pi1*(4*eta+100*e)
assert ceiling<F(3,4)
print("j =",j,"good volume >=",good,"strict heat margins >=",min(gap_a,gap_b))
print("Fourier modulus rational upper bound",ceiling,"< 3/4")
print("sine variance on lift", (tau-F(1,4))**2/2)
# Independently verify the interpolation mechanism with rational nodes.
# Chebyshev extrema for m=1,2,3 are rational. Add a separate m=12
# equispaced interpolation for the annihilation identity only.
for m in (1,2,3,12):
    alpha=F(1,1000000)
    base={1:[1,-1],2:[1,0,-1],3:[1,F(1,2),-F(1,2),-1]}.get(m)
    if base is None: base=[1-F(2*i,m) for i in range(m+1)]
    t=[(1+alpha+(1-alpha)*v)/2 for v in base]
    weights=[prod(-v/(u-v) for v in t if u!=v) for u in t]
    assert all(sum(w*v**k for w,v in zip(weights,t))==int(k==0) for k in range(m+1))
    assert all(w*(-1)**(m+i)>0 for i,w in enumerate(weights))
    norm=sum(map(abs,weights))
    if m<=3:
        z=(1+alpha)/(1-alpha)
        a,b=1,z
        for _ in range(m): a,b=b,2*z*b-a
        assert norm==a
    print("order",m,"signed moment differences 0 through",m,"zero-atom mass %.9f"%(2/(1+norm)))
