"""Test both sweep directions and the full repeated product on a spin ring."""
import numpy as np
from math import pi,ceil

def trial(n,omit_first=False):
    words=np.arange(1<<n)
    bits=((words[:,None]>>np.arange(n))&1)
    edges=bits!=np.roll(bits,-1,axis=1)
    costs=edges.sum(axis=1)
    high=costs>2
    c,s=np.cos(.38),np.sin(.38)
    # Hermitian reflection c X + s Z, compressed to c^n times X for odd n
    # plus opposite diagonal entries s^n and -s^n.
    assert n%2==0
    # for even n the diagonal is s^n I. Start at all zero.
    delta=2*c**n
    t=pi/delta
    m=ceil(4*t*t)
    events=[]
    label=0
    for j in range(n):
        for kind in ['pre','site','post']:
            if kind=='site':
                events.append((0,1<<j))
                continue
            for e in range(n):
                sites=(e,(e+1)%n)
                if (kind=='pre' and j==min(sites) and not omit_first) or (kind=='post' and j==max(sites)):
                    label+=1
                    events.append((label,edges[:,e]))
    worst=0.
    def sweep(z,reverse):
        nonlocal worst
        for tag,a in (events[::-1] if reverse else events):
            if tag:
                z[0,a],z[tag,a]=z[tag,a].copy(),z[0,a].copy()
            else:
                z[0]=c*z[0,words^a]+s*(1-2*((words&a)>0))*z[0]
            worst=max(worst,float(np.linalg.norm(z[:,high])))
    v=np.zeros((2,label+1,len(words)),dtype=complex)
    v[:,0,0]=1/np.sqrt(2)
    for _ in range(2*m):
        sweep(v[1],True)
        v=np.cos(t/(2*m))*v+1j*np.sin(t/(2*m))*v[::-1]
        sweep(v[1],False)
        v[:,1:]*=-1
    err=np.linalg.norm(v[:,0,-1])**2
    assert abs(np.linalg.norm(v)-1)<1e-9
    print(n,"omit pre-test",omit_first,"high-amplitude",worst>1e-8,"target probability > 0.99",err>.99)
    if not omit_first:
        assert worst<1e-10 and err>.99
    else:
        assert worst>1e-4
for n in [4,6,8]:
    trial(n)
trial(6,True)
