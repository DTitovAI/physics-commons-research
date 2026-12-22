"""Direct connectivity-state summation against derivatives of the apex polynomial.
No roots are estimated and no tolerance is used."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from collections import defaultdict
from math import prod
import json

assert __debug__

def states(n,edges):
    d={tuple(range(n)):Q(1)}
    for i,j,x in edges:
        if not x:continue
        nxt=defaultdict(Q,d)
        for g,w in d.items():
            a,b=sorted([g[i],g[j]])
            if a!=b:nxt[tuple(a if q==b else q for q in g)]+=x*w
        d=nxt
    return d

def gap(n,edges,marks):
    sums=[Q(0)]*4
    for g,w in states(n,edges).items():
        for bits in range(4):
            block=g
            for index,(i,j) in enumerate(marks):
                if not (bits>>index)&1:continue
                if block[i]==block[j]:break
                block=tuple(block[i] if u==block[j] else u for u in block)
            else:sums[bits]+=w
    f,g,h,k=sums
    return g*h-f*k

def spectral(masses,t,interior):
    v=[Q(0)]*4
    for labels,weight in states(len(masses),interior).items():
        poly=[weight,Q(0),Q(0),Q(0)]
        for root in sorted(set(labels)):
            m=sum(x for x,y in zip(masses,labels) if y==root)
            poly=[z*(1+t*m)+y*m for z,y in zip(poly,[0]+poly)]
        v=[a+b for a,b in zip(v,poly)]
    A,b,c,d=v
    b,c,d=b/A,c/A,d/A
    # Taylor coefficients at t are elementary symmetric functions of ell_i.
    h=(sum(masses)-b)/t
    L=b*b-2*c
    P=(h-L)/t
    B=(P-(b**3-3*b*c+3*d))/t
    C=2*(h*L-B)
    Y=h*h*L+P*P-2*h*B
    assert min(h,L,P,B,C,Y)>=0
    return A,h,L,P,C,Y

def check(m,r,inside,links,control=False):
    m=list(map(Q,m))
    r=list(map(Q,r))
    inside=[(i,j,Q(w)) for i,j,w in inside]
    k=len(m)
    A,h,L,P,C,Y=spectral(r,sum(m),inside)
    marks=[(0,1),(0,2) if k==3 else (2,3)]
    pairs=[(1,2)] if k==3 else [(0,2),(0,3),(1,2),(1,3)]
    direct=[(i,j,Q(v)) for (i,j),v in zip(pairs,links)]
    edges=[(i+k,j+k,q) for i,j,q in inside]+direct
    edges+=[(i,k+j,q*y) for i,q in enumerate(m) for j,y in enumerate(r)]
    if k==3:
        a,b,c=m
        u=Q(links[0])
        total=b*c*(L+(b+c)*P+b*c*h**2)+u*(1+2*b*c*h)+u**2
    else:
        a,b,c,d=m
        u,v,w,x=map(Q,links)
        total=((u+a*c*h)*(x+b*d*h)-(v+a*d*h)*(w+b*c*h))**2
        total+=a*b*c*d*(C+(a+b)*(c+d)*Y)
        for i,j,z in direct:
            s,l=(m[q] for q in range(k) if q not in (i,j))
            total+=s*l*((L+(s+l)*P+m[i]*m[j]*C+s*l*h*h)*z+L*z*z)
        total+=P*(b*(d*u-c*v)**2+a*(d*w-c*x)**2+d*(b*u-a*w)**2+c*(b*v-a*x)**2)
        total+=u*x*(1+2*h*(a*c+b*d)+u+x)+v*w*(1+2*h*(a*d+b*c)+v+w)
    actual=gap(k+len(r),edges,marks)
    assert actual==A*A*total and total>=0
    if min(m)>0 and sum(z>0 for z in r)>=k-2:assert total>0
    if control:
        inp=json.loads(Path("submission/graph.json").read_text())
        assert inp["n"]==k+len(r) and inp["designated"]==[0,1]
        assert [(i,j) for i,j,_,_ in inp['edges'][:2]]==marks
        assert sorted(edges)==sorted((i,j,Q(q,y)) for i,j,q,y in inp["edges"][2:])
        data=json.loads(Path('check_output.txt').read_text())
        assert -actual*prod(Q(q,y) for _,_,q,y in inp['edges'][:2])*int(data['scaled_sums']['Q'])**2==int(data['scaled_gap'])
        perturbed=edges[:]
        i,j,mass=perturbed[-1]
        perturbed[-1]=(i,j,2*mass)
        assert gap(k+len(r),perturbed,marks)!=actual
        print("Seven-site control Delta",actual)
        print("A nonproportional perturbation invalidates this substitution as expected")
    return total>0

check(['1/2',1,2,'3/2'],['1/3','1/5','3/4'],[(0,1,'4/7'),(0,2,'7/3'),(1,2,'9/8')],['4/5','7/11','9/5','3/8'],True)
for k in (3,4):
    flags=[]
    for bits in range(8):
        links=[(i,j,Q(i+3,j+1)) for b,(i,j) in enumerate(combinations(range(3),2)) if (bits>>b)&1]
        for r in ([0,0,0],[0,2,0],[1,0,2],[1,1,1],[Q(1,10),1,12]):
            for a in ([1,2,3,5][:k],[0,2,1,3][:k]):
                for other in ([0],[Q(5,7)]) if k==3 else ([0]*4,[1,2,3,6],[0,1,1,0],[1,0,3,2]):
                    flags.append(check(a,r,links,other))
    print(k,"terminals, tests, positive Delta, zero Delta",len(flags),sum(flags),len(flags)-sum(flags))
