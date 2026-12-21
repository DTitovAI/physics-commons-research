"""Independent dipole scattering and finite-interval tests. Standard library only."""
from math import pi,sin,cos,sqrt,factorial,fsum

# Values of psi(z)/z^2 and psi'(z)/z for z^2=q, including the zero-index point.
coeff=[(-1)**k*(2*k+2)/factorial(2*k+3) for k in range(10)]
def reg(q):
    if q<.36:
        a=b=0.
        for k in range(len(coeff)-1,-1,-1):
            a=q*a+coeff[k]
            b=q*b+(2*k+2)*coeff[k]
        return a,b
    x=sqrt(q)
    v=sin(x)/x-cos(x)
    return v/q,(sin(x)-v/x)/x

def channels(x,s):
    # Factor out y/x for electric and y^2 for magnetic.
    xx=x*x
    q=xx-s*s
    a,b=reg(q)
    c,d=reg(xx)
    P=xx*c
    Q=x*d
    X=-cos(x)/x-sin(x)
    Y=-cos(x)-X/x
    return q*a*Q-x*P*b,q*a*Y-x*X*b,a*Q-P*b/x,a*Y-X*b/x

def quad(s,cut,refine):
    lo=s*.4
    hi=s*.75
    for _ in range(65):
        mid=(lo+hi)/2
        if channels(mid,s)[1]<0:
            lo=mid
        else:
            hi=mid
    center=(lo+hi)/2
    a,b,_,_=channels(center,s)
    assert abs(b)<1.e-11
    eps=s*1.e-7
    halfwidth=abs(2*eps*a/(channels(center+eps,s)[1]-channels(center-eps,s)[1]))
    # Partition about the resonance on dyadic scales. Use an eight-point Gauss rule.
    points={0.,1.}
    width=halfwidth
    while width<=2:
        points.update([max(0.,center-width),min(1.,center+width)])
        width*=2
    points=sorted(points)+[1+j*.5 for j in range(1,2*cut-1)]
    assert points[-1]==cut
    pos=(.1834346424956498,.525532409916329,.7966664774136267,.9602898564975363)
    weights=(.362683783378362,.3137066458778873,.2223810344533745,.1012285362903763)
    E=[]
    M=[]
    for l,r in zip(points,points[1:]):
        h=(r-l)/(2*refine)
        for i in range(refine):
            for y,w in zip(pos,weights):
                for sign in (-1,1):
                    x=l+h*(2*i+1+sign*y)
                    a,b,c,d=channels(x,s)
                    fac=w*h*4/(x*x)
                    E.append(fac*a*a/(a*a+b*b))
                    M.append(fac*c*c/(c*c+d*d))
    return fsum(E),fsum(M),center,halfwidth

for s in (.4,.25,.125,.0625):
    coarse=quad(s,60,2)
    E,M,x,width=quad(s,120,4)
    err=max(abs(E-coarse[0]),abs(M-coarse[1]))
    assert err<1.e-5*s*s
    assert abs(E-4*pi*s*s/9)<pi*s**4 and 0<M<pi*s**4
    print("s %.5f center %.9f width %.4g I_E %.11g I_M %.11g"%(s,x,width,E,M))
    print("E/s^2 %.9f M/s^4 %.9f refinement difference %.3g"%(E/s**2,M/s**4,err))
print("quadratic coefficient %.9f"% (4*pi/9))

# Independently exercise the finite-duration bound for a two-coordinate rotation.
# Two coordinates, rotation coupling b, Fourier impulses with complex amplitudes.
for b in (.02,.2,3.):
    for weights in ((1.,-1.),(1.,1.),(1.,1j)):
        ts=(-.75,.25)
        E=sum(w*complex(sin(b*t),0) for w,t in zip(weights,ts))
        V=sum(w*cos(b*t) for w,t in zip(weights,ts))
        energy=abs(E)**2+abs(V)**2
        ref=abs(sum(weights))**2
        bound=b*b*abs(weights[0]*weights[1])*(ts[0]-ts[1])**2
        assert abs(energy-ref)<=bound+1.e-14
        sides=[abs(E+sign*1j*V)**2/2 for sign in (-1,1)]
        assert abs(sum(sides)-energy)<1.e-12
        if weights[1]==1j:
            assert abs(sides[0]-sides[1])>1.e-6
        else:
            assert abs(sides[0]-sides[1])<1.e-14
print("Finite-duration and frequency-split algebra passed. No quadrature tail certificate is claimed.")
