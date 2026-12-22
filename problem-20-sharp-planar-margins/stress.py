"""Direct rational matrix tests, including singular and zero-diagonal inputs."""
from fractions import Fraction as R
from itertools import permutations,product
import random, math, json
from pathlib import Path
if not __debug__: raise RuntimeError("assertions required")
def cm(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c
def chi(c,g):
    n=len(g)
    if n==4:
        if sum(g[i]>g[j] for i in range(n) for j in range(i+1,n))%2: return 0
        return 1 if all(g[g[i]]==i for i in range(n)) else R(-1,2)
    a=(g[1]-g[0])%5
    if any((a*i+g[0])%5!=g[i] for i in range(2,5)): return 0
    if c=='C5': return int(a==1)
    if c[0]=='D':
        if a==1:return 1
        return (1 if c=='D5+' else -1) if a==4 else 0
    return -1 if c=='F20_2' and a in (2,3) else 1
def check(rec,v,coeff):
    n=len(v)
    c=rec['case']
    A=[[x*a+y*b for a,b in v] for x,y in v]
    P=sum((1-chi(c,g))*math.prod(A[i][g[i]] for i in range(n)) for g in permutations(range(n)))
    den=math.prod(A[i][i] for i in range(n))
    z=[math.prod(v[i+1][j] for i,j in enumerate(t)) for t in product([0,1],repeat=n-1)]
    Q=[[R(q) for q in row] for row in rec['gram']]
    L=A[0][0]*sum(x*y*q for x,row in zip(z,Q) for y,q in zip(z,row))
    assert L==P-den*R(rec['margin'])>=0
    if not den: return
    w=[cm((a,b),(R(a,A[i][i]),R(b,A[i][i]))) for i,(a,b) in enumerate(v)]
    T=0
    for code in product((-1,0,1),repeat=n):
        if sum(code):continue
        e=sum(i*j for i,j in enumerate(code))%5
        C=coeff[{0:0,1:1,2:2+int(e==0)}[code.count(1)]]
        val=(C,0)
        for (x,y),k in zip(w,code):
            if k:val=cm(val,(x,y*k))
        T+=val[0]
    assert T*den==2**n*P
def run():
    p=Path(__file__).resolve().parent
    data=json.loads((p/'submission'/'proof.json').read_text())['proofs']
    coeffs=[(108,22,2,2),(680,116,22,24),(640,112,20,24),(720,120,24,24),(600,100,20,20),(680,124,20,28)]
    rng=random.Random(1342)
    for r,u in zip(data,coeffs):
        n=4 if r['case']=='A4' else 5
        vs=[[(1,0)]*n,[(1,0)]+[(0,1)]*(n-1),[(1,0)]+[(0,0)]*(n-1)]
        vs+=[[(rng.choice([-3,2]),0)]+[(rng.randrange(-6,7),rng.randrange(-6,7)) for i in range(n-1)] for j in range(21)]
        for v in vs: check(r,v,u)
        bad=list(u)
        bad[2]+=1
        try: check(r,vs[0],bad)
        except AssertionError: pass
        else:raise RuntimeError("missed frequency perturbation")
        print(r['case'],len(vs),'direct rational tests and one perturbation detected')
if __name__=='__main__':run()
