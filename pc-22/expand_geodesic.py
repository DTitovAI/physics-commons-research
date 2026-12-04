"""Exact small-amplitude expansion of the shortest-geodesic action through order six."""
from math import comb
import json
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

R,x=ring('x',QQ)
s=sp.Symbol('s')
n=6


def mul(p,q):
    return [sum((p[j]*q[k-j] for j in range(k+1)),R.zero) for k in range(n+1)]


def shift(p):
    return [R.zero]+p[:n]


def main():
    c=[x]+[R.zero]*n
    for k in range(n):
        c2=mul(c,c)
        c3=mul(c,c2)
        c4=mul(c,c3)
        correction=sum(((6*c[i-1]-8*c3[i-1])*(k-i+1)*c[k-i+1]
                        for i in range(1,k+1)),R.zero)
        c[k+1]=(-2*c2[k]+2*c4[k]-correction)/QQ(k+1)
    c3=mul(c,mul(c,c))
    h1=shift([6*v-8*w for v,w in zip(c,c3)])
    h2=shift([-2*w for w in c3])
    h1[0]=h2[0]=R.one
    H=mul(h1,mul(h2,h2))
    inv=[R.one]+[R.zero]*n
    for k in range(1,n+1):
        inv[k]=-sum((H[i]*inv[k-i] for i in range(1,k+1)),R.zero)
    Fs={}
    for k in range(1,n+1):
        u=2*x*inv[k-1]/QQ(k)
        F=0
        for (d,),v in u.items():
            if d%2==0:
                j=d//2
                F+=sp.Rational(v.numerator,v.denominator)*sp.Rational(comb(2*j,j),4**j*(2*j+2))*s**(j+1)
        Fs[k]=sp.factor(F)
    assert Fs[1]==Fs[3]==Fs[5]==0
    s0=sp.Rational(2,3)
    D=sp.diff(Fs[2],s,2).subs(s,s0)
    shift2=-sp.diff(Fs[4],s).subs(s,s0)/D
    m2=Fs[2].subs(s,s0)
    m4=Fs[4].subs(s,s0)
    m6=Fs[6].subs(s,s0)-D*shift2**2/2
    print(json.dumps(dict(F={k:str(v) for k,v in Fs.items()},min_coefficients=list(map(str,[m2,m4,m6])),
                          minimizer_shift=str(shift2))))


if __name__=='__main__':
    main()
