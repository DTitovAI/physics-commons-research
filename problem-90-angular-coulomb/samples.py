"""Floating diagnostics only. These finite sections are not used in the proof."""
import math as m
import numpy as np
if not __debug__:raise SystemExit("assertions required")

def F(T,s):
    if s>=T:return 0.
    return T*T*(m.log(T/s)-1.5)+2*T*s-s*s/2

def G(T,s):
    return sum(j*((T/(s+j))**2-1) for j in range(1,max(0,int(T-s))+1))

def phase(T,a):
    # Integral over the full continuous azimuthal momentum.
    if a>=T*T:return 0.
    if a==0:return 2*T**3/3
    s=m.sqrt(a)
    r=m.sqrt(T*T-a)
    return 2*(r**3/3 - T*T*s*m.atan(r/s)+T*a*m.asinh(r/s))

def test(T,A,c,d,N):
    j=np.arange(-N,N+1)
    mat=np.diag(j*j+A)+c/2*(np.eye(len(j),k=d)+np.eye(len(j),k=-d))
    s=np.sqrt(np.linalg.eigvalsh(mat))
    R=T*T/6400*sum(1/(1+x)**(2 if 2*(1+x)<=T else 4) for x in s if 1+x<=T)
    tr=sum(G(T,x) for x in s)
    ps=m.fsum(phase(T,A+c*m.cos(d*(i+.5)*m.pi/8192)) for i in range(16384))/16384
    sm=bl=0.
    for a in (np.arange(128)+.5)/128-.5:
        sm+=sum(F(T,m.hypot(x,a)) for x in s)/128
        ev=np.linalg.eigvalsh(mat+np.diag(2*j*a+a*a))
        bl+=sum(F(T,m.sqrt(x)) for x in ev)/128
    assert tr+R<=sm+1e-7<=bl+2e-7<=ps+3e-7
    return np.array([tr,R,sm,bl,ps])

print("T, mean, cos amplitude, frequency | quantum, budget, shifted mean, Bloch mean, phase")
for t in [(2,.03,.029,1),(5,1.2,1.2,3),(10,4.,3.7,7),(18,10.,9.95,2)]:
    a=test(*t,48)
    b=test(*t,72)
    assert max(abs(a-b))<1e-7
    print(*t,"|",*(format(v,'.8f') for v in b))
print("Finite Fourier diagnostics only, no rigorous remainder estimates for this script.")
