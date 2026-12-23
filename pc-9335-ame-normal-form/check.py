"""Exact AME and transverse-coordinate tests over Z[sqrt(2)] and F_1009."""
import itertools as it
from fractions import Fraction as F

def mul(x,y):
    a,b=x
    c,d=y
    return a*c+2*b*d,a*d+b*c
def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def four():
    # F4 in the basis 1, w, with w^2=w+1
    w=[0,2,3,1]
    return {(a,b,a^b,a^w[b]):(1,0) for a,b in it.product(range(4), repeat=2)},16

def six():
    # P. Pandya, arXiv:2610.16673v2, Table I. s denotes sqrt(2).
    data="""-12+21 -02+20 -01+10 s44 s55 s33
    -01-10 +00+54 +35+43 -15-32 -23+41 -24+52
    +02+20 -35+43 +00-54 -25+31 -13+42 +14+51
    s34 -23-41 +13+42 s50 -11+22 s05
    s53 +15-32 +25+31 +11+22 s04 s40
    s45 -14+51 +24+52 s03 s30 +12+21"""
    v={}
    for i,row in enumerate(data.splitlines()):
        assert len(row.split())==6
        for j,term in enumerate(row.split()):
            for q in range(0,len(term),3):
                s,a,b=term[q:q+3]
                v[i,j,int(a),int(b)]={'+':(1,0),'-':(-1,0),'s':(0,1)}[s]
    return v,72

def ame(d,x,h):
    for i,j in it.combinations(range(4),2):
        # Pair Gram, including all off-diagonal entries
        u,v=sorted({0,1,2,3}-{i,j})
        g={}
        for a,y in x.items():
            for b,z in x.items():
                if a[u]==b[u] and a[v]==b[v]:
                    key=a[i]*d+a[j],b[i]*d+b[j]
                    g[key]=add(g.get(key,(0,0)), mul(y,z))
        if any(g.get((i,j),(0,0))!=((h//(d*d) if i==j else 0),0)
               for i in range(d*d) for j in range(d*d)):
            return False
    return True

P=1009
root=next(j for j in range(P) if j*j%P==2)

def tangent(d,x):
    # coordinates Re, Im of each entry. Overall scale omitted.
    def no(a):
        return sum(t*d**(3-j) for j,t in enumerate(a))
    v={a:(s+t*root)%P for a,(s,t) in x.items()}
    rows={2*no(a) for a in x}
    cols=[{2*no(a)+1:c for a,c in v.items()}]
    for i in range(4):
        for j in range(d-1):
            cols.append({2*no(a)+1:c*((a[i]==j)-(a[i]==d-1)) for a,c in v.items()})
        for j,l in it.combinations(range(d),2):
            for b in range(2):
                col={}
                for a,c in v.items():
                    if a[i] in (j,l):
                        z=a[:i]+(j+l-a[i],)+a[i+1:]
                        col[2*no(z)+b]=c*(1 if b or a[i]==l else -1)
                cols.append(col)
    return cols,rows
def pivots(cols,skip):
    mat={}
    for c in cols:
        z={i:v%P for i,v in c.items() if i not in skip and v%P}
        while z:
            p=min(z)
            if p not in mat:
                c=pow(z[p],-1,P)
                mat[p]={i:t*c%P for i,t in z.items()}
                break
            r=z[p]
            for i,t in mat[p].items():
                z[i]=(z.get(i,0)-r*t)%P
                if not z[i]:
                    del z[i]
    return list(mat)
for d,(x,h) in [(4,four()),(6,six())]:
    r,k=2*d**4,4*d*d-3
    l2,c2=1+k*(r-k),1+4*d
    Q=4*d*l2*c2
    assert F(k,4*Q**2)<=F(1,(4*l2*c2)**2)
    assert h%d**2==0 and ame(d,x,h)
    cols,skip=tangent(d,x)
    js=pivots(cols,skip)
    print('d',d,'entries',len(x),'real coordinates',r,'slice rank',len(js),'free slots',r-k,'Q',Q)
    assert len(js)==len(cols)==k
    print('zero rows (zero based)',*sorted(js))
    # A repeated generator must fail the full rank condition.
    assert len(pivots(cols[:-1]+[cols[0]],skip))==k-1
    bad=dict(x)
    a=next(iter(bad))
    bad[a]=(0,0)
    assert not ame(d,bad,h)
    # Relabel a local basis and change its signs, preserving AME.
    y={((a[0]+1)%d,)+a[1:]:mul(((-1)**a[1],0),z) for a,z in x.items()}
    assert ame(d,y,h) and len(pivots(*tangent(d,y)))==k
print('finite checks passed')
