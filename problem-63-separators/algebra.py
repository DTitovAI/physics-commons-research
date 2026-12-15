"""Full interpolation test for equation (3), independent of physical examples."""
from itertools import product,combinations
from math import prod

if not __debug__:raise ValueError("assertions required")
E=(0,1)
F=(2,3)
def star(arg):
    (p,u),(q,v)=arg
    out=[(-u,(E,)),(-v,(F,)),(-u*v,(E,F)),(u*v,(E,F,(0,2)))]
    for i,r in enumerate((p,1-p)):
        out.append((v*r,(F,(i,2))))
        for j,s in enumerate((q,1-q),2):
            out.append((r*s,((i,j),)))
    for j,s in enumerate((q,1-q),2):
        out.append((u*s,(E,(0,j))))
    return [t for t in out if t[0]]

def ok(edges):
    labels=list(range(4))
    for x,y in edges:
        a,b=labels[x],labels[y]
        if a==b:return 0
        labels=[a if k==b else k for k in labels]
    return 1

def sums(args):
    totals=[0]*4
    for words in product(*map(star,args)):
        w=prod(x for x,_ in words)
        g=sum((e for _,e in words),())
        for i,a in enumerate(((),(E,),(F,),(E,F))):
            totals[i]+=w*ok(g+a)
    return totals

def dist(x,y):
    (p,u),(q,v)=x,y
    return p+q-2*p*q-u-v

basis=[(0,0),(1,0),(0,1)]
states=list(product(basis,repeat=2))
for r in range(1,4):
    for args in product(states,repeat=r):
        a,b=[[dist(i[j],k[j]) for i,k in combinations(args,2)] for j in range(2)]
        if r==1:
            assert sums(args)==[1,1,1,1]
        if r==2:
            x,y=a[0],b[0]
            assert sums(args)==[x+y-x*y,y,x,0]
        if r==3:
            assert 2*sums(args)[0]==sum(a)*sum(b)-2*sum(x*y for x,y in zip(a,b))
            assert sums(args)[1:]==[0,0,0]
    print("rank",r,"ordered interpolation inputs",len(states)**r,"OK")
print("All four insertions verified by separate affinity in (p,u) and (q,v) per factor.")
