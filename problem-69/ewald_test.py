"""Independent floating-point Ewald check of the normalization and twist convention."""
import itertools
from math import cos, exp, pi, sqrt
import numpy as np
from math import erfc as real_erfc

erfc = np.vectorize(real_erfc, otypes=[float])


def fourier(shifts, twist, t):
    p = len(shifts)
    acc = 0.
    indices = np.arange(p)
    for x,y in itertools.product(range(-9,10), repeat=2):
        r = np.hypot(x,y)
        if not r:
            continue
        k = np.array([x,y])
        q = exp(-2*pi*t*r)
        for l in range(1,26):
            shift = shifts[(indices+l)%p] + ((indices+l)//p)[:,None]*twist - shifts
            acc += q**l/r*(np.cos(2*pi*(shift@k)).mean()-(-1)**((x+y)*l))
    return acc


def ewald(shifts, twist, t, alpha, cut=13):
    p = len(shifts)
    a = t**(-1/3)
    cell = a*np.array([[1.,0.,0.],[0.,1.,0.],[*twist,p*t]])
    pos = a*np.column_stack([shifts, np.arange(p)*t])
    volume = abs(np.linalg.det(cell))
    integer = np.array(list(itertools.product(range(-cut,cut+1), repeat=3)))
    images = integer@cell
    real = 0.
    for i in range(p):
        for j in range(p):
            radii = np.linalg.norm(images + pos[j]-pos[i], axis=1)
            radii = radii[radii>1e-12]
            real += np.sum(erfc(alpha*radii)/radii)
    g = integer[np.any(integer!=0,axis=1)]@(2*pi*np.linalg.inv(cell).T)
    g2 = np.square(g).sum(axis=1)
    s2 = np.abs(np.exp(1j*(g@pos.T)).sum(axis=1))**2
    rec = 2*pi/(p*volume)*np.sum(np.exp(-g2/(4*alpha**2))/g2*s2)
    return real/(2*p)+rec-alpha/sqrt(pi)-pi*p/(2*volume*alpha**2)


if __name__ == "__main__":
    examples = [
        (1/2, [[0,0],[1/2,1/2]], [0,0]),
        (5/12, [[0,0],[1/3,2/5],[2/9,1/6]], [1/8,-1/7]),
        (1/2, [[0,0],[3/8,1/2],[1/16,1/32],[1/2,5/8]],[0,0]),
        (0.6, [[0,0]], [1/3,2/7]),
    ]
    for t,shifts,twist in examples:
        s,b=np.array(shifts,dtype=float),np.array(twist,dtype=float)
        ref = np.array([[0,0],[.5,.5]])
        a=t**(-1/3)
        d=s[np.roll(np.arange(len(s)),-1)].copy()-s
        d[-1] += b
        defect=(1-np.cos(2*pi*(d-.5))).sum(axis=1).mean()
        diff=fourier(s,b,t)
        en = []
        for alpha in (1.15,1.8):
            e=ewald(s,b,t,alpha)
            estar=ewald(ref,np.zeros(2),t,alpha)
            assert abs(a*(e-estar)-diff)<3e-11
            en.append(e)
        assert abs(en[0]-en[1])<3e-11
        if t==.5 and len(s)==2: assert abs(en[0]+1.4442307515)<2e-9
        assert diff + 5e-12 >= exp(-2*pi*t)*defect/25
        print(f"p={len(s)} t={t:.9f} E={en[0]:.12f} a(E-E*)={diff:.12f} D={defect:.9f}")
