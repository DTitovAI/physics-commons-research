"""Integer-only verification of the PC-90463 bound. Python 3.9+, stdlib."""
from math import comb
from itertools import permutations
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json
if not __debug__:
    raise SystemExit("Run without -O")
K=109
D=512
N=9
def variables():
    for a in range(10):
        for b in range(a,10-a):
            for c in range(b,10-a-b):
                for d in range(0,10-a-b-c,2):
                    yield (a,b,c,d)
def v(a,b,c,d=0):
    return tuple(sorted((a,b,c)))+(d,)
def u(i):return (0,0,i,0)
def poly(n,j,i):
    # coefficient in (1+3x)^(n-i) (1-x)^i
    return sum(comb(i,l)*comb(n-i,j-l)*(-1)**l*3**(j-l)
               for l in range(max(0,j+i-n),min(i,j)+1))
def verify(data,omit=False):
    eq=data['equal'].copy()
    pos=data['nonneg'].copy()
    mat=data['gram']
    assert all(type(x) is int for x in eq.values())
    assert all(type(x) is int and x>=0 for x in pos.values())
    q=defaultdict(int)
    # MacWilliams first moment and the total bias cap
    kl=eq.pop('KL',0)
    for k in range(10):
        q[u(k)]+=kl*(K*(27-4*k)-D*(k==1))
    r=pos.pop('sigma',0)
    q[u(0)]+=120**2*r
    q[u(1)]-=1000**2*r
    for j in range(10):
        q[u(j)]+=pos.pop('u'+str(j),0)
        s=pos.pop('S'+str(j),0)
        b=pos.pop('B'+str(j),0)
        for k in range(10):
            q[u(k)]+=poly(9,j,k)*(s*(-1)**k+b*K*K)-b*D*(j==k)
    # Positive shifted complements and signed unshifted complements
    for f in [0,1]:
        for j in range(9):
            w=pos.pop('R%d-%d'%(f,j),0)
            t=pos.pop('new%d-%d'%(f,j),0)
            if omit:t=0
            c0=poly(8,j,0)
            q[u(0)]+=c0*(w*(9*38**2*20000+38*256*9*400)+t*9*38**2)
            q[u(1)]+=c0*(w*(38*256*10**6+256**2*20000)+t*256*(8*K-256))
            for k in range(9):
                h=(-1)**(f*k)*poly(8,j,k)
                if k:q[u(k)]+=4*K*K*(9-k)*(w*20000+t)*h
                q[v(k,1,0)]-=8*K*K*t*h
    assert not pos
    gram=[]
    for tag,H in mat.items():
        assert len(tag)==5 and set(tag)<={'0','1'}
        h,l,r,f,b=map(int,tag)
        assert h+l<=1
        n=10-r-h-2*l
        assert len(H)==n and all(len(row)==n for row in H)
        assert all(type(x) is int for row in H for x in row)
        W=[[sum(x*y for x,y in zip(R,S)) for S in H] for R in H]
        gram.append((h,l,r,f,b,W))
    # Projector and compression identities
    rows=[]
    for k in range(10):
        a=eq.pop('idem'+str(k),0)
        b=eq.pop('same'+str(k),0)
        c=eq.pop('outside'+str(k),0)
        q[u(k)]-=D*a
        if k:q[v(1,k-1,0)]-=D*b
        if k<9:q[v(1,k,0)]-=D*c
        rows.append((a,b,c))
    assert not eq
    for label in variables():
        x,y,z,d=label
        e=N-x-y-z-d
        for A,B,C in set(permutations((x,y,z))):
            i=B+C+d
            j=A+C+d
            k=A+B+d
            a,b,c=rows[k]
            q[label]+=K*(a+b*(k-2*d)+c*(3*(N-k)-4*C))
            for h,l,r,f,b,W in gram:
                if r and not e:continue
                g=2*C-d if h else ((C+d)*(e-r)-A*B if l else 1)
                if g==0:continue
                scale=K*(4000 if r else 1)*(-1)**(f*k)
                if b:scale=(D*(1120 if r else 1) if k==0 else 0)-scale
                if r:scale*=e
                assert h+l<=min(i,j)<=max(i,j)<=N-r-l
                q[label]+=scale*g*W[i-h-l][j-h-l]
    assert set(q)==set(variables()) and len(q)==109
    zero=q.pop(u(0))
    largest=max(abs(x) for x in q.values())
    return zero,largest
def bias():
    # 4/x^2 times Xiang's quadratic, squared bias and linear terms
    x=F(109,64)
    c0=4*(16*x*x-154*x+216)/x**2
    c1=288*(2-x)/x**2
    c2=-4*(80*x*x-10*x-24)/x**2
    s=F(3,25)
    assert c0+c1*s+c2*s*s<0 and c1+2*c2*s<0 and c2<0
    # Optional baseline comparison with the published preprint at 110.
    x=F(110,64)
    assert 640*x**3-6240*x*x+9866*x-1824<0
def main():
    data=json.loads(Path(__file__).with_name('certificate.json').read_text())
    bias()
    c,r=verify(data)
    print("Bias bound checked. Moment coordinates: 109. Gram factors:",len(data['gram']))
    print("Coefficient of unit moment:",c)
    print("Largest absolute residual:",r)
    assert D<5*K and D**2*125<6000**2
    assert c+6000*r<0
    print("Strict integer margin:",-c-6000*r)
    c1,r1=verify(data,omit=True)
    assert c1+6000*r1>=0
    print("Negative control passed. Removing the signed-complement terms spoils this certificate.")
if __name__=='__main__':main()
