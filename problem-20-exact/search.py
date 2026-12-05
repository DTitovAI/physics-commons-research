"""Optional floating search that originally located the symmetric minima. No certificate input."""
from collections import Counter
from itertools import permutations,product
import numpy as np
from scipy.optimize import minimize

RNG = np.random.default_rng(312533)


def fourier(case):
    coeff = Counter()
    for p in permutations(range(5)):
        a,b = (p[1]-p[0])%5,p[0]
        affine = all(p[j]==(a*j+b)%5 for j in range(5))
        h = {"C5":int(a==1),"D5+":int(a in (1,4)),"F20_2":1 if a in (1,4) else -1}[case]
        weight = 1-int(affine)*h
        if weight:
            for eps in product((-1,1),repeat=5):
                exponent = tuple((eps[j]-eps[p.index(j)])//2 for j in range(1,5))
                coeff[exponent] += weight
    return np.array(list(coeff)),np.array(list(coeff.values()))/32


def wrapped(x):
    return (x+np.pi)%(2*np.pi)-np.pi


def run(case):
    k,w = fourier(case)
    def objective(x):
        phase = k@x
        return np.cos(phase)@w,(-np.sin(phase)*w)@k
    found = []
    for _ in range(160):
        start = RNG.uniform(-np.pi,np.pi,4)
        found.append(minimize(objective,start,method="BFGS",jac=True,options={"gtol":1e-11}))
    best = min(found,key=lambda v:v.fun)
    z = np.r_[0,best.x]
    for a in (1,2,3,4):
        for b in range(5):
            x = wrapped(z[[(a*j+b)%5 for j in range(1,5)]]-z[b])
            if 0<x[0]<np.pi/2 and -np.pi<x[1]<-np.pi/2 and max(abs(x+x[::-1]))<1e-5:
                print(case,format(best.fun,'.13f'),format(np.tan(x[0]/2),'.9f'),
                      format(-1/np.tan(x[1]/2),'.9f'),
                      "frequencies",dict(Counter(round(r.fun,8) for r in found)))
                return
    raise RuntimeError("no reflection-symmetric representative found")


if __name__=="__main__":
    for name in ("C5","D5+","F20_2"):
        run(name)
