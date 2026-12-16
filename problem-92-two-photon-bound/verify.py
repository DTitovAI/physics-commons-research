"""Exact examples by multiplying creation polynomials, without third-party packages."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import json
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
zero,one=(0,0),(1,0)
def plus(x,y):
    return x[0]+y[0],x[1]+y[1]
def mul(x,y):
    return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def dot(x,y):
    s=zero
    for a,b in zip(x,y):
        s=plus(s,mul(a,b))
    return s
def herald(cols,hk,i,j):
    # Coefficients before dividing by the fourth power of the common
    # denominator and sqrt(2) for the Bell state. For repeated detectors
    # the physical result also has the factor sqrt(2!) from Fock norms.
    out={}
    for l in (0,1):
        terms={():one}
        for c in (i,2+j,4+l,6+l):
            t={}
            for m,v in terms.items():
                for s,w in enumerate(cols[c]):
                    if w==zero:continue
                    key=tuple(sorted(m+(s,)))
                    t[key]=plus(t.get(key,zero),mul(v,w))
            terms=t
        for m,v in terms.items():
            if m[1]<4 and m[2:]==hk:
                key=m[:2]
                out[key]=plus(out.get(key,zero),v)
    return {k:v for k,v in out.items() if v!=zero}
def control():
    v=json.loads(Path(__file__).with_name('submission').joinpath('circuit.json').read_text())
    assert v['polynomial']==[-2,0,1] and v['denominator']==2
    assert v['interval']==dict(lower=1,upper=2,bits=0)
    def read(a):
        assert not a[1] and len(a[0])<=2
        return tuple((a[0]+[0,0])[:2])
    cols=[[read(t) for t in col] for col in zip(*v['matrix'])]
    assert len(cols)==8 and all(len(c)==8 for c in cols)
    for i,j in product(range(8),repeat=2):
        assert dot(cols[i],cols[j])==(4*(i==j),0)
    assert v['heralds']==[[4+i,6+j] for i,j in product(range(2),repeat=2)]
    total=Q(0)
    for h,k in v['heralds']:
        for i,j in product(range(2),repeat=2):
            s=(-1)**(i*j+(1-i)*(h-4)+(1-j)*(k-6))
            assert herald(cols,(h,k),i,j)=={(i,2+j):(0,s*4)}
        total+=Q(2*4**2,2*2**8)
    assert total==Q(1,4)
    print('Exact 8-column control, 4 heralds, success',total)
    assert herald(cols,(4,4),0,0)=={}
    assert herald(cols,(4,4),1,0)!={}
    print('Negative control: rejecting an input-dependent branch')
def examples():
    # Signed, one-based mode numbers. Repetition adds coefficients.
    tests=[
       ('two-way',17,[1,[5,4],3,[6,2],[5,2,-4],2,[6,4,-2],[-4,-4]]),
       ('one-way',15,[1,[5,4],3,6,[5,2,-4],2,[6,4],[-4,-4]]),
       ('mixed ranks',23,[1,[2,3,3,5],[3,3,5],6,[5,-3],[3,2,2],[6,4],-4]),
       ('bunched',13,[1,[2,5],3,[4,5],5,2,5,[-4,-4]])]
    for name,sq,raw in tests:
        cols=[]
        for e in raw:
            a=e if isinstance(e,list) else [e]
            cols.append([(a.count(i)-a.count(-i),0) for i in range(1,7)])
        assert sum(dot(v,v)[0] for v in cols)==sq<25
        hk=(4,4) if name=='bunched' else (4,5)
        for i,j in product(range(2),repeat=2):
            assert herald(cols,hk,i,j)=={(i,2+j):((-1)**(i*j),0)}
        print(name,'projected contraction',str(sq)+'/25','success',Q(1+(hk[0]==hk[1]),2*5**8))
def scalars():
    # Exact scalar regression. The continuum bounds are proved in the paper.
    d=[Q(i,20) for i in range(21)]
    for a,b,m,n in product(d[::4],d[::4],d,d):
        assert 1+a*a*m*m+b*b*n*n+(a*b*(2*a*b-m*n))**2==4*(a*b)**2+(a*m-b*n)**2+(1+a*b*m*n-2*(a*b)**2)**2
        for r in [Q(1),Q(7,10)]:
            assert 1+m*m+(r*n)**2+(r*(2*a*b-m*n))**2==4*r*a*b+(m-r*n)**2+(1+r*(m*n-2*a*b))**2
    for u,c in product(d[1:],d[1:]):
        if u+c>1:continue
        if 2*c<=1:
            assert 2*c+max(0,1-c/u)*c*u/(c+u)<=1
        else:
            k=(1-u)/(2*c)
            assert k>=Q(1,2) and 2*c*k+u==1
            z=1-u-c
            if z:assert 4*k+1/(2*z)>=Q(9,2)
    print('Scalar identities and both budget regimes passed')
if __name__=='__main__':
    control()
    examples()
    scalars()
