"""Independent floating-point sanity check of the extrema, not an error proof.
Uses dealiased periodic vorticity products and Runge-Kutta. Requires NumPy.
"""
import numpy as np


def run(n,steps,nu):
    t = .25
    h = t/steps
    axes = (0,1,2)
    grid = np.arange(n)*(2*np.pi/n)
    x,y,z = np.meshgrid(grid,grid,grid,indexing="ij")
    phase = np.stack([np.sin(z+.17),np.sin(x+.51),np.sin(y+.77)],axis=-1)
    k = np.stack(np.meshgrid(*([np.rint(np.fft.fftfreq(n)*n)]*3),indexing="ij"),axis=-1)
    k2 = np.sum(k*k,axis=-1,keepdims=True)
    safe = (np.max(abs(k),axis=-1,keepdims=True)*3<n) & (k2>0)
    shell = k2[...,0]==1
    def freq(u):
        return np.fft.fftn(u,axes=axes,norm="forward")
    def phys(b):
        return np.fft.ifftn(b,axes=axes,norm="forward").real
    def rhs(b):
        omega = phys(1j*np.cross(k,b))
        m = freq(np.cross(phys(b),omega))
        m = safe*(m-k*np.sum(m*k,axis=-1,keepdims=True)/np.maximum(k2,1))
        return m-nu*k2*b, -np.vdot(b[shell],m[shell]).real
    def simulate(squares):
        u = phase*np.sqrt(squares)
        fourth = np.mean(np.sum(u*u,axis=-1)**2)
        p = sum(squares[j]*squares[(j+1)%3] for j in range(3))
        assert abs(fourth-(27/8-p/4))<1e-11
        b = safe*freq(u)
        total = 0.
        for step in range(steps):
            a,e = rhs(b)
            c,g = rhs(b+h*a/2)
            d,j = rhs(b+h*c/2)
            f,l = rhs(b+h*d)
            b = b+h*(a+2*c+2*d+f)/6
            total += h*(e+2*g+2*j+l)/6
        return total
    a = .633966
    v = [simulate(case) for case in ([1,1,1],[3,0,0],[a,3-a,0],[3-a,a,0],[.22,1.53,1.25])]
    return np.array([v[0],v[1],v[2],v[3],(v[2]-v[3])/2,v[4]])


if __name__ == "__main__":
    print("N steps nu | center, shear, two swapped edge data, half difference, interior")
    for nu in (0.,1e-6):
        small = run(15,12,nu)
        big = run(20,24,nu)
        for n,s,v in ((15,12,small),(20,24,big)):
            print(n,s,nu,*("%.11f"%x for x in v),flush=True)
        assert np.max(abs(small-big))<3e-8
        assert abs(big[1])<1e-11 and .0229245<big[0]<.0229320
        assert .0001168829<big[4]<.0001168837 and big[0]/(2*big[4])>98
    print("Two-resolution floating-point checks passed.")
