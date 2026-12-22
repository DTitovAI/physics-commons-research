"""Exact tests of the mass allocation, including erasures. Python standard library."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json

def require(condition):
    if not condition:
        raise ArithmeticError("verification failed")

def point(t):
    return 2*t/(1+t*t), (1-t*t)/(1+t*t)

def check(r,k,H,z,s,delta,small):
    # +/-1 are signs and 0 here denotes an erasure.
    signs = (-1,1)
    labels = (-1,1,0)
    d = F(4,7)
    L, e = (F(15,14),F(1,2)) if small else (F(1),d)
    h = H*s
    require(z*z+s*s == 1 and s>=0 and H*H==(1-k*k)*(1-r*r))
    require(L+e==1+d)
    p = {a:(1+a*r*k)/2 for a in signs}
    q = {b:(1+b*r*z)/2 for b in signs}
    avg = {(a,b):(1+a*r*k+b*r*z+a*b*k*z)/4 for a,b in product(signs,repeat=2)}
    cap = {b:2*min(avg[a,b] for a in signs) for b in signs}
    left = L*(H-h)
    x = {}
    for b in signs:
        x[b] = min(left,cap[b]-h/2,delta*q[b]/e-h/2)
        left -= x[b]
        require(x[b]>=0)
    x[0]=left
    require(left>=0)
    # Constant part of the residual, reconstructed from both branches.
    R = {(a,b):avg[a,b]-h/4-x[b]/2 for a,b in product(signs,repeat=2)}
    for a in signs:
        R[a,0] = delta*p[a]-(L-1)*h/2-x[0]/2
    for b in signs:
        R[0,b] = delta*q[b]-e*h/2-e*x[b]/L
    R[0,0]=delta**2-e*x[0]/L
    require(min(R.values())>=0)
    require(sum(R.values())+(1+d)*H==(1+delta)**2)
    for a in labels:
        need = (1+delta)*p[a]-L*H/2 if a else (1+delta)*delta-e*H
        require(sum(R[a,b] for b in labels)==need)
    for a,b in product(signs,repeat=2):
        for t in (-1,1):  # Both endpoints suffice for affine dependence.
            joint = R[a,b]+h*(1+a*b*t)/4+x[b]/2
            require(joint==avg[a,b]+a*b*t*h/4 and joint>=0)
    return left>0

def grid():
    pts=[point(F(i,12)) for i in range(13)]
    for delta,K in [(F(1,2),F(5,7)),(F(17,33),F(1411,1889))]:
        require(K==(2*delta+delta**2)/(2-delta**2))
        counts=[0,0,0]
        for (r,t),(k,u) in product(pts,repeat=2):
            H = t*u
            if k>K and H>1-k+delta*(1-r*k):
                continue
            bob = {(sgn*z,s) for z,s in pts for sgn in (-1,1)}
            for sign in (-1,1):
                den = 1+sign*r*k
                if den:
                    for v in (-1,1):
                        bob.add((v*(r+sign*k)/den,H/den))
            for z,s in bob:
                idx=int(k>F(1,2))
                counts[idx]+=1
                counts[2]+=int(check(r,k,H,z,s,delta,not idx))
        print('eta',1/(1+delta),'low/high/idle erasure', *counts)
    k,r=F(9,10),F(3,4)
    require((1-k+F(17,33)*(1-r*k))**2 < (1-k*k)*(1-r*r))
    print('failure of balanced budget beyond range confirmed')

def calibration():
    exp = json.loads((Path(__file__).resolve().parent/'submission'/'witness.json').read_text())
    bell = exp['bell']
    local=max(sum(bell[i][j][a[i]][b[j]] for i,j in product(range(2),repeat=2))
              for a in product(range(3),repeat=2) for b in product(range(3),repeat=2))
    require(local==0)
    t=F(1,4000000)
    cutoff=2*(1+t)/(3+t)
    require(F(33,50)<F(2,3)<cutoff<F(2,3)+F(1,10**6))
    out=json.loads((Path(__file__).resolve().parent/'check_output.txt').read_text())
    for eta,label in [(F(33,50),'target_gap'),(F(2,3)+F(1,10**6),'calibration_gap')]:
        require(F(out[label])==eta*t*t/(1+t*t)*(eta*(3+t)/(1+t)-2))
    print('control: 81 deterministic strategies, local bound',local,'strict above',cutoff)

if __name__=='__main__':
    grid()
    calibration()
