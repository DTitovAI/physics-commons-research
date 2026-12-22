"""Rational 8-qubit test. Gaussian-integer two-dimensional blocks.
Python 3.9+, NumPy. This file does not import the floating point check."""
from fractions import Fraction
from random import Random
import numpy as np
k=8
N=2**k
m=N-1
t=np.arange(N)
wt=np.array([bin(i).count("1") for i in range(N)])
sgn=1-2*(wt%2)
H=sgn[t[:,None]&t]
rng=Random(90162)
def block(seed):
    # Entries are pairs of real and imaginary integer numerators.
    # seed 0 is the balanced benchmark with common divisor sqrt(2).
    f,g,u=[np.zeros((2,N),dtype=np.int64) for _ in range(3)]
    def phase(z):
        a,b=z
        return rng.choice([(a,b),(-a,-b),(-b,a),(b,-a)])
    def flip(y,z):
        a,b=y
        c,d=z
        return np.array([a*c+b*d,b*c-a*d])
    for i in range(N//2):
        if seed:
            a,b=rng.choice([(3,4),(4,3),(5,0),(0,5)])
            f[:,i],g[:,i],u[:,i]=phase((a,0)),phase((b,0)),phase((1,0))
        else:
            c=(-1)**(int(wt[i])*(int(wt[i])-1)//2)
            f[:,i],g[:,i],u[:,i]=(c,0),(0,c),(sgn[i],0)
        u[:,~i]=u[:,i]
        f[:,~i]=flip(u[:,i],f[:,i])
        g[:,~i]=-flip(u[:,i],g[:,i])
    den=25 if seed else 2
    assert np.all(np.sum(f*f+g*g,axis=0)==den)
    return f,g,u,den
def product(x,y):
    return np.array([x[0]*y[0]+x[1]*y[1],x[1]*y[0]-x[0]*y[1]])
def raw(f,g,den):
    # Unnormalized Pauli amplitudes at denominator N*den.
    # A squared pair of Walsh numerators is <= 2*(2*N*den)^2.
    # Even the full positive sum fits int64.
    assert 2*(2*N*den)**2 * N * 2 * 3**(2*k) < 2**63
    S=0
    for a in t:
        b=t[(t|a)==m]
        for mask,h,l in [(a,f,g),(m^a,g,f)]:
            one=product(h[:,a^t],f)@H
            two=product(l[:,m^a^t],g[:,::-1])@H
            r=one[:,None,:]+sgn[b,None]*two[:,None,:]
            S+=int(np.sum((r*r).sum(axis=0)*3**(k-wt[mask|(b[:,None]^t)])))
    return Fraction(S,(N*den)**2)
def formula(f,g,u,den):
    # I(h) computed from all proper disjoint pairs via character sums.
    ans=Fraction(5**k+1,2)
    for h in [f,g]:
        v=0
        for a in t:
            d=product(h[:,a^t],h)
            for s in t[((t&a)==0)&(t!=(m^a))]:
                v+=int(sgn[s])*2**int(k-wt[s])*int(np.sum(d*d[:,s^t]))
        ans+=Fraction(v,N*den**2)
    w=2*(f*f).sum(axis=0)-den
    x=w@H
    y=(w*u)@H
    for r in t:
        j=int(wt[r])
        term=4*int(y[:,r]@y[:,r])-2*(5**(k-j)+1)*int(x[r])**2
        ans+=Fraction(3**j*term,(2*den*N)**2)
    return ans
if __name__=='__main__':
    for seed in range(5):
        f,g,u,den=block(seed)
        S=raw(f,g,den)
        assert S==formula(f,g,u,den)
        assert S<=291329 and (S==291329)==(seed==0)
        print("k=8 sample",seed,"score",S,"exact identity OK")
