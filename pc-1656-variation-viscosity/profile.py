"""Whole step, periodic proxy, no band selection. Numerical diagnostic only."""
import numpy as np
from math import ceil

def full(T,n,period=4):
    # At physical time 1 and viscosity 1/T use physical Fourier coefficients.
    # A pulse of height one occupies [0,1] inside a periodic box.
    # Sample at cell midpoints so no value is assigned at a jump.
    j=np.arange(1,n//2)
    w=j*(2*np.pi/period)
    k=w/T
    b=1j*k+3*k*k
    f=-.5*(b+np.sqrt(b*b-4*k**4))
    s=k**4/f
    a=np.exp(s*T)
    h=np.exp(f*T)
    tau=(a-h)/(s-f)
    # Original physical matrix, without a characteristic-coordinate transform.
    u=h+(-k*k-f)*tau
    v=-k*k*tau
    deriv=(1-np.exp(-1j*w))*np.exp(1j*w*period/(2*n))/period
    def sample(positive,dc):
        return np.fft.irfft(np.r_[dc,positive,0],n=n)*n
    x=(np.arange(n)+.5)*period/n
    du=sample(u*deriv,0)
    dv=sample(v*deriv,0)
    tv=np.hypot(du,dv).mean()*period
    pulse=deriv/(1j*w)
    err1=sample(u*pulse,1/period)-(x<1)
    err2=sample(v*pulse,0)
    err=np.hypot(err1,err2).mean()*period
    return np.array([tv,err])

if __name__=='__main__':
    assert __debug__
    print('eps=2^-m, box length 4. Whole two-edge pulse. Physical time 1.')
    print(' m      TV       L1 error     TV/T^(1/8)   L1*T^(5/8)  relative grid difference')
    rows=[]
    for m in [8,10,12,14,16,18,20]:
        T=2.**m
        n=2**(ceil(3*m/4)+4)
        lo=full(T,n)
        hi=full(T,2*n)
        rel=max(abs(lo/hi-1))
        print('%2d   %.6f   %.9f   %.6f       %.6f      %.3g' %
              (m,hi[0],hi[1],hi[0]*T**(-1/8),hi[1]*T**(5/8),rel))
        rows.append(hi)
        assert rel<0.003
    assert all(a[0]<b[0] and a[1]>b[1] for a,b in zip(rows,rows[1:]))
    print('Final four doublings, slopes vs 1/epsilon: %.5f %.5f' %
          tuple(np.log2(rows[-1]/rows[-3])/4))
