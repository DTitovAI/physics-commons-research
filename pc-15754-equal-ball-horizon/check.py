"""Exact spot checks and a random-access generator. Coverage follows from proof.md."""
from fractions import Fraction as Q
from math import isqrt, comb
from itertools import product
import sys

def data(d):
    assert d>=2
    n=16*d
    B=n+2
    H=isqrt(64*d-1)+1
    A=(128*(d+1)**2*H**d)**2
    D=[A*B**i for i in range(d)]
    R=d*sum(D)
    M=8*R**2
    return n,B,H,A,D,R,M

def centre(z):
    *_,D,R,M=data(len(z))
    h=sum(min(j%M,(-j)%M)**2 for j in z)
    return tuple(Q(M*M*j-b*h,M**3) for j,b in zip(z,D))

def spectrum(n):
    p={j:Q(comb(2*n,n+j),4**n) for j in range(-n,n+1)}
    s={j:p.get(j,Q(0))/2-(p.get(j-1,Q(0))+p.get(j+1,Q(0)))/4
       for j in range(-n-1,n+2)}
    assert sum(p.values())==1 and sum(s.values())==0
    assert s[0]==p[0]/(2*n+2)
    assert sum(map(abs,s.values()))<=1
    return p[0],s[0]

def replay():
    for d in [2,3,4,5,6,8,16,32,64]:
        n,B,H,A,D,R,M=data(d)
        b,t=spectrum(n)
        main=b**d/16-d*t*b**(d-1)
        loss=Q(3*(d+1)**2,isqrt(A))
        assert main-loss>Q(1,128*H**d)
        assert Q(R,M)<=Q(1,8)
        assert Q(1,8)+Q(R,M)*(Q(1,8)+Q(R,4))<=Q(11,64)<Q(1,4)
        for j in range(d):
            assert D[j]-(n+1)*sum(D[:j])==A
        assert D[1]-B*D[0]==0  # deliberate test just beyond the frequency cutoff
        for a in [0,1,M//2-1,M//2,M//2+1,M-1,-1]:
            z=[a+i%3 for i in range(d)]
            c=centre(z)
            assert all(M**3%v.denominator==0 for v in c)
            k=[i%3-1 for i in range(d)]
            ck=centre([x+M*y for x,y in zip(z,k)])
            assert ck==tuple(x+y for x,y in zip(c,k))
            adj=centre([z[0]+1]+z[1:])
            assert sum((j-i)**2 for i,j in zip(c,adj))>=Q(7,8*M)**2
        print('d',d,'digits in M',len(str(M)),'digits in number of centres',len(str(M**d)) if d<=16 else 'omitted')
        if d==4:print('M',M,'radius 1 /',4*M)
    n,B,H,A,D,*_=data(2)
    assert min(abs(i*D[0]+j*D[1]) for i,j in product(range(1-B,B),repeat=2) if i or j)==A
    # A constant half-integer coordinate, a simultaneous fold and a segment ending on folds
    def h(x):return sum(min(t%1,(-t)%1)**2 for t in x)
    for v,x in [([Q(1),0,0,0],[0,Q(1,2),0,Q(-1,2)]),
                ([Q(1,2)]*4,[Q(1,4)]*4),
                ([Q(3,5),Q(-4,5),0,0],[Q(-1,10),Q(3,10),0,0])]:
        for a in range(16):
            f=[h([t+Q(2*a+b,32)*s for t,s in zip(x,v)]) for b in range(3)]
            assert f[0]-2*f[1]+f[2]==Q(2,32**2)
    print('Exact arithmetic checks passed.')
if __name__=='__main__':
    if len(sys.argv)>1:
        z=list(map(int,sys.argv[1:]))
        print('centre modulo one',*[v%1 for v in centre(z)])
        print('common radius',Q(1,4*data(len(z))[-1]))
    else:replay()
