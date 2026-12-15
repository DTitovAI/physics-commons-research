"""Pressure-jet minor for the inverse theorem. Standard Python only, no floating-point arithmetic."""
from itertools import permutations
from math import isqrt
from fractions import Fraction
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('Assertions required')
values = json.loads((Path(__file__).parent/'submission'/'star.json').read_text())['terms']
coef = [Fraction(t['coefficient']) for t in values]
assert coef == [Fraction(i,50000) for i in (16820,-8547,17300,6921)]

def test(P):
    assert all(P%k for k in range(2,isqrt(P)+1)) and P>50000
    a,b,c,d = (t.numerator*pow(t.denominator,-1,P)%P for t in coef)
    def const(z):
        return [z%P]+[0]*n
    def sm(*rows):
        return [sum(t)%P for t in zip(*rows)]
    def sc(c,z):
        return [(c*t)%P for t in z]
    def mul(x,y):
        return [sum(x[k-i]*y[i] for i in range(k+1))%P for k in range(n+1)]
    def shift(x):
        return [0]+x[:-1]
    def dot(x):
        return [i*t%P for i,t in enumerate(x)]
    def solve(M,r):
        m=len(r)
        aug=[list(row)+[v] for row,v in zip(M,r)]
        det=1
        for i in range(m):
            piv=next(j for j in range(i,m) if aug[j][i]%P)
            if piv!=i:
                aug[i],aug[piv]=aug[piv],aug[i]
                det=-det
            det=det*aug[i][i]%P
            aug[i]=sc(pow(aug[i][i],-1,P),aug[i])
            for j in range(m):
                if j!=i:
                    aug[j]=sm(aug[j],sc(-aug[j][i],aug[i]))
        return det,[row[-1] for row in aug]
    def equations(v,h,w):
        # w is sqrt(u/(v*(1-2h))). Three polynomial equations suffice.
        g=sm(const(1),sc(-2,h))
        u=mul(mul(v,g),mul(w,w))
        Au=mul(u,sm(const(b),sc(2*c,v),sc(d,mul(v,v))))
        B=sm(const(a),sc(2*b,v),sc(c,mul(v,v)))
        p=sm(Au,sc(-1,B))
        q=sc(2,mul(sm(v,sc(-1,u)),sm(const(b),sc(c,v))))
        vp=sm(dot(v),v,sc(-1,mul(v,w)))
        mp=sm(sc(2,dot(h)),h,sc(-1,shift(sm(Au,B))))
        force=sm(mul(g,sm(dot(p),sc(-1,q))),mul(Au,sm(h,shift(p))))
        return (vp,mp,force),u
    vhw=[[1],[0],[1]]
    for n in range(1,11):
        def coeff(z):
            rows,_=equations(*(r+[x] for r,x in zip(vhw,z)))
            return [r[n] for r in rows]
        b0=coeff([0,0,0])
        cols=[sm(coeff([int(i==j) for i in range(3)]),sc(-1,b0)) for j in range(3)]
        det,y=solve(list(zip(*cols)),sc(-1,b0))
        assert det%P and coeff(y)==[0,0,0]
        for row,x in zip(vhw,y):
            row.append(x)
    eq,u=equations(*vhw)
    assert not any(any(row) for row in eq)
    v=vhw[0]
    def powers(z):
        out=[const(1)]
        for _ in range(6):
            out.append(mul(out[-1],z))
        return out
    U,V=powers(u),powers(v)
    rows=[]
    for t in range(7):
        for i in range(t//3+1):
            for j in range(i,(t-i)//2+1):
                ijk=(i,j,t-i-j)
                if ijk!=(0,2,4):
                    terms=sorted(set(permutations(ijk)))
                    def moment(weight):
                        return sm(*(sc(weight(l,m,k),mul(U[l],V[m+k])) for l,m,k in terms))
                    density=moment(lambda l,m,k:1)
                    radial=moment(lambda l,m,k:2*l-1)
                    hoop=moment(lambda l,m,k:2*m-1)
                    assert radial[0]==hoop[0]
                    rows.append([density[0]]+radial+hoop[1:])
    assert len(rows)==22
    det,_=solve(rows,[0]*22)
    assert det%P
    print('prime',P,'nonzero 22 by 22 determinant',det%P)

if __name__=='__main__':
    for prime in (1000003,1000033,1000037):
        test(prime)
