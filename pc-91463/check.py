"""Split-circle force. Diagnostic spectral computations, no interval claims."""
import numpy as np
from math import pi,exp,log,sin
def solve(L,n,full=True):
    # Midpoint sine analysis using an odd extension.
    k=np.arange(1,n+1,dtype=float)
    phase=np.exp((-.5j*pi/n)*k)
    t=(k-.5)/n
    def transform(c):
        return np.imag(-np.fft.rfft(np.r_[c,-c[::-1]])[1:]*phase)
    def synth(s):
        return np.fft.irfft(np.r_[0,-1j*s/phase])[:n]
    p=(pi*pi/4)*k/L
    d=1/np.tanh(p)
    # Derivatives of coth(p(L)) up to order three.
    b=-p/L; c=2*p/L**2; g=-6*p/L**3
    v=1-d*d; w=-2*d*v; u=-2*v*v-2*d*w
    kern=[d/k,v*b/k,(w*b*b+v*c)/k,(u*b**3+3*w*b*c+v*g)/k]
    h=L-np.log(2*np.cosh((2*t-1)*L))
    for i in range(200):
        C=np.cosh(h)
        hh=synth(transform(C/C.mean())*kern[0])
        err=max(abs(h-hh)); h=hh
        if err<2e-14:break
    assert err<2e-12
    C=np.cosh(h); S=np.sinh(h)
    m=C.mean(); R=C/m
    F=pi/m; H=F*pi/(4*L)
    z=2*np.exp(-p)/(1-np.exp(-2*p))
    middle=synth(transform(R)*z/k)
    I=np.mean(np.cosh(middle))
    if not full:return H,F,F*I-2
    # Differentiation of the same discrete equations; all derivative arrays are raw.
    from math import comb
    hs=[h]; ms=[m]; rs=[R]; sets=[transform(R)]
    for order in [1,2,3]:
        inh=0
        if order==2:inh=C*hs[1]**2
        if order==3:inh=3*C*hs[1]*hs[2]+S*hs[1]**3
        lhs=sum(comb(order,i)*ms[i]*rs[order-i] for i in range(1,order))
        rhs=sum(comb(order,i)*kern[i]*sets[order-i] for i in range(1,order+1))
        x=np.zeros(n)
        for step in range(150):
            y=inh+S*x
            r=(y-R*y.mean()-lhs)/m
            v=transform(r)
            xx=synth(v*kern[0]+rhs)
            ee=np.max(abs(xx-x)); x=xx
            if ee<2e-13:break
        assert ee<1e-10
        ms.append(y.mean());rs.append(r);sets.append(v);hs.append(x)
    a=ms[1]/m
    b=ms[2]/m-a*a
    c=ms[3]/m-3*a*b-a**3
    D=2-F
    rate=4*L*L*a/(pi*(1+L*a)*D)
    h1=a+L*b
    G=2/L+b/a-h1/(1+L*a)-a*F/D
    Gp=-2/L**2+c/a-(b/a)**2-(2*b+L*c)/(1+L*a)+(h1/(1+L*a))**2-b*F/D+2*a*a*F/(D**2)
    # Partial Hilbert-Schmidt diagnostic of the unweighted derivative on even functions.
    j=np.arange(1,min(256,n),2)
    m2=(S/m)**2
    sin2=transform(m2)[j-1]/n
    cos2=np.fft.rfft(m2)[j].real*np.cos(pi*j/n)/n+np.fft.rfft(m2)[j].imag*np.sin(pi*j/n)/n
    pj=sets[0][j-1]/n
    hs2=np.sum(kern[0][j-1]**2*((1+pj**2/2)*np.mean(m2)-cos2-pj*sin2))
    assert hs2>=0
    return H,F,F*I-2,rate,G,Gp,hs2**.5

if __name__=="__main__":
    print("Short end. L, scaled correction to H, scaled correction to F")
    for L in [6,8,10,12,14]:
        H,F,_=solve(L,8192,False)
        print(L,'%.5f %.6f'%((H*exp(L)/(2*pi)-1)*exp(L), (F-4*H/pi*log(2*pi/H))/H**2))
    print("Targets %.5f %.6f"%(-8/pi,-16/pi**3))
    print("Long end. L, inferred leading amplitude (with the H correction removed)")
    for L in [.8,.6,.5,.4]:
        H,F,err=solve(L,16384,False)
        # use the middle integral for very small deficits
        dd=2-F+err
        print(L,'%.6f'%(dd*exp(pi*H)*(1+pi*H*dd/2)))
    print("Grid n, tested L count, signs of d log f / dL, min d2 log f/dL2 near root,")
    print("max displacement error, max truncated HS diagnostic, transition L,H, rate")
    for n in (512,1024,2048):
        grid=np.linspace(.9,14,132)
        ys=np.array([solve(L,n) for L in grid])
        gs=ys[:,4]
        assert all(gs[grid<=2.8]<0) and all(gs[grid>=3.2]>0)
        j=(grid>=2.7)&(grid<=3.3)
        assert all(ys[j,5]>0)
        L=3.
        for i in range(5):
            H,F,err,rate,G,Gp,nu=solve(L,n)
            L-=G/Gp
        print(n,len(grid),sum(gs<0),sum(gs>0),'%.5f %.1e %.5f %.8f %.8f %.7f'%(
            np.min(ys[j,5]), np.max(abs(ys[:,2])),np.max(ys[:,6]),L,H,rate))
        assert abs(G)<1e-10
    print("Numerical diagnostics only. No certification between sampled values.")
