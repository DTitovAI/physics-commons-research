"""Own arithmetic checks. No third-party code or data. Python >=3.9."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial
from collections import Counter

def radial(m):
    # Terms through q^(m+1) after factoring out the endpoint Laplace scale.
    # r_i=1-q z_i, X_i-1 = -4q z_i+2 q^2 z_i^2.
    K=m+1
    deg=[1]+[2]*(m-2)+[1]
    def integrate(a,b):
        out=Counter()
        for powers in product(range(K+1),repeat=m-1):
            if sum(powers)>K-a-b:
                continue
            for density in product(range(K+1),repeat=m-2):
                k=sum(powers)+sum(density)
                if k>K-a-b:
                    continue
                ex=[i+j+h for i,j,h in zip((0,)+powers,powers+(0,),(0,)+density+(0,))]
                coeff=F(4**sum(powers))
                for i in powers:
                    coeff/=factorial(i)
                for u,pu in ([(1,-4),(2,2)] if a else [(0,1)]):
                    for v,pv in ([(1,-4),(2,2)] if b else [(0,1)]):
                        if k+u+v>K:
                            continue
                        xp=ex[:]
                        xp[0]+=u
                        xp[-1]+=v
                        z=coeff*pu*pv
                        for l,d in zip(xp,deg):
                            z*=F(factorial(l),(4*d)**l)
                        out[k+u+v]+=z
        return out
    Z,A,B,D=[integrate(*s) for s in [(0,0),(1,0),(0,1),(1,1)]]
    return [sum(D[i]*Z[k-i]-A[i]*B[k-i] for i in range(k+1)) for k in range(K+1)]

def counts(K,p,q):
    # x,y uniform in [-1,1]. Cross matrix [[1,3],[2,6]]/64.
    def one(a,b,r,k):
        poly=[F(1)]
        for j in range(k):
            poly=[(a*a+b*b)*v+2*a*b*u for v,u in zip(poly+[F(0)],[F(0)]+poly)]
        return sum((c/(r+i+1) for i,c in enumerate(poly) if (i+r)%2==0),F(0))
    return sum(one(1,2,p,k)*one(1,3,q,k)/((2*k+1)*factorial(2*k)*64**(2*k))
               for k in range(K//2+1))
def rows():
    C={(0,2):1,(0,3):3,(1,2):2,(1,3):6}
    yield 'unequal',4,C,64,((0,1),3),((2,3),2),14
    for m in (2,3,4):
        C={(i,j):1 for i in range(2*m-2) for j in (i//2*2+2,i//2*2+3)}
        yield 'chain'+str(m),2*m,C,64 if m<4 else 1024,((0,1),1),((2*m-2,2*m-1),1), {2:16,3:11,4:8}[m]
def generate():
    import json
    from pathlib import Path
    for name,n,C,den,(a,p),(b,t),K in rows():
        edges=list(combinations(range(n),2))
        def obs(e,r):
            return [dict(coefficient=[1,1],powers=[r*int(e==u) for u in edges])]
        w=dict(n=3,sites=n,couplings=[[C.get(u,0),den] for u in edges],f=obs(a,p),g=obs(b,t),order=K)
        path=Path('controls')/name
        path.mkdir(parents=True,exist_ok=True)
        (path/'witness.json').write_text(json.dumps(w,separators=(',',':'))+'\n')
        print(name,'Taylor order',K)
if __name__=='__main__':
    import sys
    for m in (2,3,4):
        series=radial(m)
        assert series == [F(0)]*(m+1)+[F(1,4*16**(m-2))]
        print('layers',m,'D series',*[str(v) for v in series])
    K=14
    Z,A,B,D=[counts(K,p,q) for p,q in [(0,0),(3,0),(0,2),(3,2)]]
    S=F(12,64)
    tail=3*S**(K+1)/factorial(K+1)
    lo=(D*Z-(A+tail)*(B+tail))/(Z+tail)**2
    hi=((D+tail)*(Z+tail)-A*B)/Z**2
    assert 0<lo<=hi
    print('unequal rational lower',lo,'upper',hi)
    print('unequal decimal display',float(lo),float(hi))
    if '--controls' in sys.argv:
        generate()
