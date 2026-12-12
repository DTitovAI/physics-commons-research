"""Independent quadrature of the signed increment and a square-circulation identity.
Numerical consistency checks, not an asymptotic inference. Requires NumPy.
"""
import numpy as np
if not __debug__: raise SystemExit('Enable assertions')
def verify(N,r):
    # Set H=1. Compute the increments themselves and use uniform samples of x and the fast phase.
    # Sum the angle quadrature in blocks. The s and x rules are exact for the cubic trigonometric polynomial.
    samples=max(256,int(16*N*r))
    angle=(np.arange(samples)+.5)*2*np.pi/samples
    x=(np.arange(12)*2*np.pi/12)[None,:,None]
    phase=(np.arange(8)*2*np.pi/8)[None,None,:]
    def low(x):
        return np.cos(x)/(1+N**-2)+.25*np.sin(2*x)/(1+4*N**-2)
    def high(x,s,z,t):
        return np.sqrt(2)*((z-t)*(1+.5*np.sin(x))*np.sin(s)+t*.5*np.cos(x)*np.cos(s)/N)
    signed=0.
    for i in range(0,samples,64):
        z=np.cos(angle[i:i+64])[:,None,None]
        t=np.sin(angle[i:i+64])[:,None,None]
        dx=r*z
        delta=(t*(low(x+dx)-low(x))+high(x+dx,phase+N*r*(z+t),z,t)-high(x,phase,z,t))
        signed+=np.sum(delta**3)
    l=.5/(1+N**-2)+(1/32)/(1+4*N**-2)
    return signed/(12*8*samples*r*l)
results=[]
for n in (16,32,64,128,256):
    ratio=verify(n*n,1/n)
    results.append(ratio)
    print('N=%d r=1/%d signed per shear flux and length %.7f'%(n*n,n,ratio))
assert abs(results[-1]-1.5)<.02
# Uniform normalized Gaussian-core variance in a fixed orientation.
# This tests the fractional-power Riemann sum directly, using an expanding scaling window.
for b in (4,8,16,32):
    k=np.arange(b,b**4+1,dtype=float)
    r=b**(-2.)
    var=np.sum(4*np.sin(k*r/2)**2*k**(-5/3))/r**(2/3)
    print('core dimensionless variance, b=%d %.6f'%(b,var))
assert 3.8<var<4.2
# Check the square-average vorticity identity on a single Fourier mode.
for k in np.array([[1.,3.],[0.,5.],[2.,0.],[3.,-2.]]):
    u=np.array([-k[1],k[0]])
    for s in (.15,.9,2*np.pi/3):
        # Line integrals of u exp(i k.x) around a centered counterclockwise square.
        a,b=k*s/2
        sinc=lambda z:np.sinc(z/np.pi)
        line=2j*s*(-u[0]*sinc(a)*np.sin(b)+u[1]*sinc(b)*np.sin(a))
        area=1j*s**2*(k[0]*u[1]-k[1]*u[0])*sinc(a)*sinc(b)
        assert abs(line-area)<2.e-12
print("Signed, core and square checks passed.")
