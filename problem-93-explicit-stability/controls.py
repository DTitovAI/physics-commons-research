"""Generate two exact test circuits. Python 3.9+, standard library."""
from fractions import Fraction as F
from pathlib import Path
from math import lcm,isqrt
from functools import reduce
import json
from uniform import U,t2,s,one,zero,I,mul,add
# In Q(s,r)[T]/(T^2-6-2sr), gamma=s+T.
def step(k):
    a,b=k[:4],k[4:]
    return add(mul(s.x,a),mul(t2.x,b))+add(a,mul(s.x,b))
pows=[(1,)+(0,)*7]
for _ in range(8): pows.append(step(pows[-1]))
def convert(v):
    A=[list(map(F,line)) for line in zip(*pows[:8],v)]
    for i in range(8):
        j=next(j for j in range(i,8) if A[j][i])
        A[i],A[j]=A[j],A[i]
        A[i]=[x/A[i][i] for x in A[i]]
        for k in range(8):
            if k!=i: A[k]=[a-A[k][i]*b for a,b in zip(A[k],A[i])]
    return [row[-1] for row in A]
poly=[-z for z in convert(pows[8])]+[F(1)]
assert all(z.denominator==1 for z in poly)
poly=list(map(int,poly))
bits=160
L=2**(bits+20)
def gamma_floor(delta):
    q=isqrt(2*L*L)+delta
    v=isqrt(6*L*L)+delta
    h=isqrt(6*L*L+2*L*v)+delta
    return (q+h)//2**20
lo=gamma_floor(0)
hi=gamma_floor(1)+1
def sign(x):
    return sum(a*(x**k)*(1<<((8-k)*bits)) for k,a in enumerate(poly))
assert sign(lo)*sign(hi)<0
def circuit(mix):
    # R is on slots 0,1; apply an optional input rotation on 2,6.
    P=[[one*(5 if i<2 else 13) if i==j else 12*I if i+j==1 else zero
        for j in range(6)] for i in range(6)]
    B=[[sum(P[i][k]*U[k][l]*P[j][l].bar() for k in range(6) for l in range(6))
        for j in range(6)]+[zero] for i in range(6)]
    den=6*13**2
    B.append([zero]*6+[one*den])
    if mix:
        # Rational point from half-angle parameter 2/35.
        assert 1221**2+140**2==1229**2
        for row in B:
            a,b=row[2],row[6]
            row[:]=[v*1229 for v in row]
            row[2],row[6]=1221*a+140*b,-140*a+1221*b
        den*=1229
    order=[4,0,5,1,2,3,6]
    def part(x,i):
        v=(zero.x+x) if i in (2,3) else (x+zero.x)
        return [z/den for z in convert(v)]
    entries=[[[part(x,i) for x in (B[i][j].x,B[i][j].y)] for j in order] for i in order]
    D=reduce(lcm,(z.denominator for row in entries for entry in row for a in entry for z in a))
    def clear(v):
        x=[int(z*D) for z in v]
        while x and x[-1]==0: x.pop()
        return x
    mat=[[[clear(x) for x in a] for a in row] for row in entries]
    return dict(polynomial=poly,interval=dict(lower=lo,upper=hi,bits=bits),denominator=D,matrix=mat)
if __name__=='__main__':
    for flag,folder in [(False,"submission"),(True,"example")]:
        path=Path(folder)/"circuit.json"
        b=json.dumps(circuit(flag),separators=(',',':'))+'\n'
        if path.exists(): assert path.read_text()==b
        else:
            path.parent.mkdir(exist_ok=True)
            path.write_text(b)
        print(folder, "verified", poly)
