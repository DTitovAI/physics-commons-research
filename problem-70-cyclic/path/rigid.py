"""Interval checks for projector geometry and two-column PPT tests. All norms are HS unless noted."""
from pathlib import Path
import json
from itertools import combinations
import flint
from flint import arb,acb,acb_mat,ctx
ctx.prec=352
base=Path(__file__).resolve().parent
archive=json.loads((base/'seeds.json').read_text())
rec={r['id']:r for r in archive['records']}
assert len(rec)==len(archive['records'])==2
perm=[1,2,0,7,8,6,4,5,3]
def mat(a):
    return acb_mat([[acb(*x) for x in row] for row in a])
def eye(n):
    return acb_mat([[int(i==j) for j in range(n)]for i in range(n)])
I=eye(9)
def adj(X):return X.transpose().conjugate()
def permute(X,k):
    return acb_mat([[X[i,j] for j in k] for i in k])
def frob(X):
    return sum(abs(e)**2 for e in X.entries()).sqrt()
def proj(name):
    W=mat(rec[name]['columns'])
    return W*(adj(W)*W).inv()*adj(W)
A=permute(proj('integer_106'),perm)
B=proj('integer_84')
T=(1+arb(17).sqrt())/4
def radius(v):
    v=arb(v)
    return ((16*T*v-4*(T+v)-9-(7*(16*v*v-8*v-9)).sqrt())/(4*T*v)).sqrt()
def leading(X,n):
    return acb_mat([[X[i,j] for j in range(n)] for i in range(n)])
def definite(X):
    for k in range(1,X.nrows()+1):
        d=leading(X,k).det()
        assert d.imag.contains(0) and d.real>0,(k,d)
def dichotomy(X,Y):
    H=X+Y-I
    for _ in range(6):
        H=(3*H-H*H*H)/2
    return (I+H)/2
def gap():
    H=A+B-I
    definite(H*H-I*(arb(74)/100)**2)
    assert (arb(3)/4).cos()<arb(74)/100
    assert (arb(39)/100)**64 < arb('1e-24')
def refine(depth):
    assert 0<=depth<=4
    nodes=[A,B]
    err=arb(0)
    for k in range(depth):
        nxt=[]
        for X,Y in zip(nodes,nodes[1:]):
            nxt.extend([X,dichotomy(X,Y)])
        nodes=nxt+[nodes[-1]]
        assert 2*4**6*err<arb('0.1')
        err=4**6*err+arb('1e-24')
    return nodes,err
def blocks(p,c,den,v,eps):
    assert all(len(line)==3 and min(line)>=0 and sum(line)==den and line[i]==0 for i,line in enumerate(c))
    Y=I+p*v
    for i,j in combinations(range(3),2):
        for pt in (False,True):
            order=[(a,b) for b in (i,j) for a in range(3)]
            def elem(a,b,f,g):
                weight=arb(c[b][i+j-b])/den if b==g else arb(1)
                h,k=(g,b) if pt else (b,g)
                return weight*Y[3*a+h,3*f+k]
            M=acb_mat([[elem(a,b,f,g) for f,g in order] for a,b in order])
            definite(M-eye(6)*eps)
def cayley(k):
    for i in range(3):
        for j in range(3):
            assert k[i][j][0]==-k[j][i][0] and k[i][j][1]==k[j][i][1]
    x=mat(k)/1000
    return (eye(3)+x)*(eye(3)-x).inv()
def tensor(u,v):
    return acb_mat([[u[i//3,j//3]*v[i%3,j%3] for j in range(9)] for i in range(9)])
def run():
    if not __debug__: raise RuntimeError('Assertions required')
    gap()
    nodes,err=refine(4)
    assert err<arb('1e-10')
    w=json.loads((base/'witness.json').read_text())
    for name,Q,s,v,d,r in [('106',A,0,arb(9)/4,520,554),('84',B,-1,arb(49)/20,546,602)]:
        row=w[name]
        blocks(Q,row['c'],1000,v,0)
        W=tensor(cayley(row['K']),cayley(row['L']))
        R=W*Q*adj(W)
        half=[frob(R-nodes[j])+3*err for j in (s,8)]
        assert all(x<arb(d)/1000 for x in half) and radius(v)>arb(r)/1000
        print(name,'enclosed distances rounded for display',*[round(float(x),7) for x in half],'upper bound',d/1000,'radius >',r/1000)
    for X in nodes:
        blocks(X,[[0,48,52],[44,0,56],[46,54,0]],100,arb(21)/10,arb(9)/1000)
    assert 2*arb(2).sqrt()*(arb(3)/4)**2/4 < arb(2)/5
    assert (3*err+arb(2)/5/16**2)*arb(21)/10 < arb(9)/1000
    assert radius(arb(21)/10)>arb(511)/1000
    print('17 nodes, 102 strictly positive shifted matrices. Uniform v=21/10, tube radius > 511/1000.')
    print('Both one-sided endpoint balls verified.')
if __name__=='__main__':run()
