"""Finite Fourier diagnostics, supplemental to the proofs. Requires NumPy."""
import numpy as np

def roots(k):
    # k > 0. The product formula avoids cancellation on the slow branch.
    b = 1j*k+3*k**2
    fast = -(b+np.sqrt(b*b-4*k**4))/2
    slow = k**4/fast
    return slow,fast

def algebra():
    A = np.array([[0,1],[0,1]])
    B = np.array([[1,1],[1,2]])
    H = np.array([[1,-1],[-1,2]])
    R = np.array([[1,1],[0,1]])
    assert (H@A==np.diag([0,1])).all()
    assert (H@B+B@H==np.diag([0,6])).all()
    assert (R@np.array([[0,-1],[1,3]])==B@R).all()
    assert (np.linalg.eigvalsh([H,B])>1/3).all()
    k = np.geomspace(1.e-7,1.e3,401)
    s,f = roots(k)
    assert max(s.real)<0 and max(f.real)<0
    assert abs(s[0].imag/k[0]**3-1)<1.e-10
    assert abs(s[0].real/k[0]**4+3)<1.e-10
    assert np.max(abs((s+f+1j*k+3*k**2)/k))<1.e-9
    print('Matrix checks passed. 401 nonzero sampled wavenumbers have strict decay.')

def band(T, n, theta=0):
    # One smooth subband for one edge. Filter rescaling preserves the L1 norm.
    y = np.arange(n)*(16/n)
    sel = (y>0.28)&(y<1.10)
    k = y[sel]/T**0.25
    s,f = roots(k)
    u = (y[sel]-0.28)/0.82
    cutoff = np.exp(4-1/(u*(1-u)))
    p = -f/(s-f)
    s = s-theta*k*k
    out = []
    for a in [p*np.exp(T*s),p*np.exp(T*s)/(1j*k),p*(np.exp(T*s)-1)/(1j*k),p/(1j*k)]:
        m = np.zeros(n,complex)
        m[sel]=a*cutoff
        out.append(abs(np.fft.ifft(m)).sum())
    return np.array(out)

def main():
    algebra()
    print('T=2^m    band L1       /T^(1/8)     evolved prim.  /T^(3/8)  error/T^(3/8)  grid diff')
    end = []
    for m in range(12,45,4):
        T=2.**m
        n = max(8192, int(64*T**0.25))
        q=band(T,n)
        v=band(T,2*n)
        err=max(abs(q/v-1))
        assert err < 0.0001
        assert abs(v[2]-v[1]) <= v[3]*(1+1.e-9)
        assert v[3] < 3*T**.25
        print('%6d  %11.6f   %11.6f     %12.6f   %10.6f    %10.6f     %.2e' %
              (m,v[0],v[0]/T**.125,v[1],v[1]/T**.375,v[2]/T**.375,err))
        end.append(v)
    slopes=np.log2(end[-1][:2]/end[-3][:2])/8
    assert np.max(abs(slopes-[1/8,3/8]))<.002
    print('Evolved terms over the last eight doublings, slopes %.6f and %.6f' % tuple(slopes))

    print('Damping crossover. theta exponent, filtered norm, norm * theta^(1/4)')
    peaks = []
    for m in (10,14,18,22):
        theta=2.**(-m)
        T=theta**(-2)
        b=T**(-.25)
        assert T*b**4==theta*T*b**2==1
        assert theta*(T*b**3)**2==1
        val=band(T,int(128*T**0.25),theta)[0]
        print('%3d  %10.6f   %10.6f' % (m,val,val*theta**.25))
        peaks.append(val)
    print('Crossover slope against inverse theta: %.6f' % (np.log2(peaks[-1]/peaks[-2])/4))
    assert abs(np.log2(peaks[-1]/peaks[-2])/4-.25)<.002

if __name__=='__main__':
    main()
