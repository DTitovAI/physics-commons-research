"""Rational endpoint tests for the cost proof. No optimized Python mode."""
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import json

def det(a):
    if len(a)==1: return a[0][0]
    return sum((-1)**j*a[0][j]*det([r[:j]+r[j+1:] for r in a[1:]]) for j in range(len(a)))

def corners():
    T=[('uniform',[Q(1,4)]*4)]
    for i in range(4):
        T.extend([('star',[Q(j==i) for j in range(4)]),
                  ('triangle',[Q(1-2*(j==i),2) for j in range(4)])])
    for typ,d in T:
        p=[(k,l) for k,l in combinations(range(4),2) if d[k]+d[l]]
        for s in product([-1,1],repeat=len(p)):
            a=[[Q(k==l)*d[k] for l in range(4)] for k in range(4)]
            for (k,l),e in zip(p,s):
                a[k][l]=a[l][k]=e*(d[k]+d[l])/2
            yield typ,a

def check():
    assert __debug__
    obj=json.loads((Path(__file__).parent/'submission'/'packing.json').read_text())
    M=obj['gram']
    k=len(M)-4
    assert k in (1,2) and det(M)==(4 if k==1 else 192)
    print("Control Gram determinant",det(M))
    u=Q(37,50) if k==1 else Q(13,20)
    D=(1+3*u/2)*(1-u/2)
    E=(1+u)**2*(1-u/2)**2
    N=(1-u/2)*(1+u/2)**3
    assert E-D==-u**3*(2-u)/4<0
    R={'star':1+u*u/(4*D), 'triangle':(2+2*u)/3, 'uniform':1+u/4}
    assert Q(1,2)<=u<=Q(4,5) and max(R.values())==1+u/4
    groups={t:[] for t in R}
    for t,a in corners():
        b=[[int(i==j)+u*a[i][j] for j in range(4)] for i in range(4)]
        for i in range(1,5):assert det([r[:i] for r in b[:i]])>0
        value=det(b)
        if t!='uniform':
            assert value==D or (t=='triangle' and value==E)
        assert value*(2-R[t])**k>1
        groups[t].append(value)
    assert [len(v) for v in groups.values()]==[32,32,64]
    assert [min(v) for v in groups.values()]==[D,E,N]
    costs=[min(v)*(2-R[t])**k for t,v in groups.items()]
    targets={1:[Q(2981,2500),Q(630868581,625000000),Q(26405223957,20000000000)],
             2:[Q(241081,213300),Q(64304361,64000000),Q(18044339031,16384000000)]}
    assert costs==targets[k]
    print("128 corner checks at trace excess",u,"k",k)
    print("Joint cost lower bounds (star, triangle, uniform)", *costs)
    top=Q(5,2) if k==1 else Q(9,10)
    v=min(top,Q(1))
    values=[(1+top)*(1-top/4)**k,(1-v/2)*(1+v/2)**3*(1-v/4)**k]
    if k==1:values.extend([Q(1,2)*Q(3,2)**2*(Q(1,2)+s)*(1-s/4) for s in (Q(1),top)])
    assert min(values)>1
    print("Diagonal nonzero endpoints", *values)
    odd=[y for y in product([0,1],repeat=4) if sum(y)%2]
    even=[y for y in product([0,1],repeat=4) if not sum(y)%2]
    axes=[tuple(2*c-1 for c in y) for y in even if y[0]==0]
    for x in product(range(9), repeat=4):
        if min(sum(abs(b-8*c) for b,c in zip(x,y)) for y in odd)<=8:continue
        assert sum(abs(sum((b-4)*t for b,t in zip(x,a))) for a in axes)<=16
    print("Cube mesh points",9**4)
if __name__=='__main__': check()
