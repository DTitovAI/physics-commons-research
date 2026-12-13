"""Illustrative finite-volume diagnostics on a coupled triangular two-field flux.
u_t+(u^2/2)_x=e u_xx, z_t+(z+u^2/2)_x=e z_xx.
Only a grid check. The theorem uses continuous estimates.
"""
from math import fsum
assert __debug__
def variation(a):
    return fsum(abs(a[i]-a[i-1]) for i in range(len(a)))
for n in (512,1024):
    # Period 2, time 1, CFL=1/2 for the transported field.
    dx, dt, e = 2/n, 1/n, 1/4096
    D = e*dt/(dx*dx)
    assert dt/dx+2*D <= 1
    u = [max(0,1-abs(i-n//4)*dx*32)/8 for i in range(n)]
    z = [0.0]*n
    m0, tv0 = fsum(u), variation(u)
    def step(u,z,steps):
        for _ in range(steps):
            flux = [x*x/4 for x in u]
            jump = [flux[i]-flux[i-1] for i in range(n)]
            z = [x-(x-z[i-1])/2-jump[i]+D*(z[i-1]-2*x+z[(i+1)%n])
                 for i,x in enumerate(z)]
            u = [x-jump[i]+D*(u[i-1]-2*x+u[(i+1)%n]) for i,x in enumerate(u)]
        return u,z
    v,w = step(u,z,n)
    p,q = step(u,z,n//2)
    assert step(p,q,n//2) == (v,w)
    assert abs(fsum(v)-m0) < 1e-11 and abs(fsum(w)) < 1e-11
    assert min(v)>=0 and variation(v)<tv0 and variation(w)>0
    print(n, "mass conserved, split grid run matched, TV(u), TV(z):",
          "%.7f"%variation(v), "%.7f"%variation(w))
