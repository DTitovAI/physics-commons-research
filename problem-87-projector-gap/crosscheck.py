"""Independent rational checks in the unnormalized polynomial spin basis (stdlib only)."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, prod
import json


def spin_dot(x,i,j):
    a,b = x[i],x[j]
    yield x,F((2-a)*(2-b))
    for s,coef in ((1,(4-a)*b),(-1,a*(4-b))):
        if coef:
            y=list(x); y[i]+=s; y[j]-=s
            yield tuple(y),F(coef,2)


def check_projector():
    for x in product(range(5),repeat=2):
        y={x:F(1)}
        for shift in (0,3,5,6):
            z=defaultdict(F)
            for state,a in y.items():
                for t,b in spin_dot(state,0,1):
                    z[t]+=a*b
                z[state]+=shift*a
            y=z
        for t in product(range(5),repeat=2):
            expected=(F(comb(4,t[0])*comb(4,t[1]),comb(8,sum(t)))
                      if sum(t)==sum(x) else F(0))
            assert y.get(t,0)/2520==expected
    return 25*25


def trial(L,k):
    a=defaultdict(int)
    for zs in product(range(k+1),repeat=L):
        x=tuple(k+zs[i]-zs[i-1] for i in range(L))
        a[x]+=(-1)**sum(zs)*prod(comb(k,m) for m in zs)
    return {x:v for x,v in a.items() if v}


def direct_energy(amplitudes,L):
    metric={x:prod(12//comb(4,i) for i in x) for x in amplitudes}
    norm=sum(a*a*metric[x] for x,a in amplitudes.items())
    total=F(0)
    for x,a in amplitudes.items():
        for i in range(L):
            for y,b in spin_dot(x,i,(i+1)%L):
                if y in amplitudes:
                    total+=amplitudes[y]*metric[y]*a*b
    return total/norm


def matmul(a,b):
    return [[sum(u*v for u,v in zip(row,col)) for col in zip(*b)] for row in a]


def kron(a,b):
    return [[a[i][j]*b[k][l] for j in range(2) for l in range(2)]
            for i in range(2) for k in range(2)]


def high_transfer():
    mats=[[[0,0],[1,0]],[[1,0],[0,-1]],[[0,-1],[0,0]],[[0,0],[0,0]],[[0,0],[0,0]]]
    norm=[[F(0) for _ in range(4)] for _ in range(4)]
    ins=[[F(0) for _ in range(4)] for _ in range(4)]
    for m in range(5):
        op=kron(mats[m],mats[m])
        for i,j in product(range(4),repeat=2):
            norm[i][j]+=F(op[i][j],comb(4,m))
        for n in range(5):
            ket=matmul(mats[m],mats[n])
            for (k,l),val in spin_dot((m,n),0,1):
                op=kron(matmul(mats[k],mats[l]),ket)
                for i,j in product(range(4),repeat=2):
                    ins[i][j]+=F(op[i][j]*val,comb(4,k)*comb(4,l))
    assert norm==[[F(1,4),0,0,F(1,6)],[0,F(-1,4),0,0],[0,0,F(-1,4),0],[1,0,0,F(1,4)]]
    assert ins==[[F(-7,16),0,0,F(-1,4)],[0,F(-7,16),0,0],[0,0,F(-7,16),0],[0,0,0,F(-7,16)]]
    return norm,ins


def trace(x):
    return sum(row[k] for k,row in enumerate(x))


def check_trial(L):
    energies=[]
    for k in (1,2):
        amps=trial(L,k)
        for i in range(L):
            values=defaultdict(int)
            j=(i+1)%L
            for x,a in amps.items():
                rest=tuple(x[t] for t in range(L) if t not in (i,j))
                values[rest,x[i]+x[j]]+=a
            assert all(t==0 for t in values.values())
        energies.append(direct_energy(amps,L))
    z=1+3*F(-1,2)**L+5*F(1,10)**L
    mu=F(-1,2)+F(6,5)*F(-1,2)**(L-1)-F(1,10)**(L-1)
    assert energies[1]==9*L*mu/z and energies[1]<F(-9,2)*L
    norm,ins=high_transfer()
    power=[[int(i==j) for j in range(4)] for i in range(4)]
    for _ in range(L-2):
        power=matmul(power,norm)
    assert energies[0]==L*trace(matmul(ins,power))/trace(matmul(matmul(power,norm),norm))
    assert energies[0]>=-4*L+2
    assert energies[0]-energies[1]>F(L,2)+2
    return {'length':L,'high_spin_energy':str(energies[0]),'singlet_energy':str(energies[1])}


if __name__=='__main__':
    print(json.dumps({'quartic_projector_entries':check_projector(),
                      'direct_trial_energies':[check_trial(n) for n in (4,6,8)]},indent=2))
