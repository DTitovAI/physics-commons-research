"""Exact reconstruction of the seven-state closure. Python 3.10+, no solver."""
from proofcheck3 import *
from step import states, trial, specs, nodes, extra
def expand(six):
    assert len(six)==6 and all(type(x)==int and 0<abs(x)<64 for x in six)
    M=[0]
    for z in six:
        a=abs(z);j=len(M)
        for i in range(j):
            b=abs(M[i]);r=(F[a][b]-F[j][i])%4
            assert r%2==0
            M.append((1-r)*(-1 if z<0 else 1)*(-1 if M[i]<0 else 1)*(a^b))
    return M
def run():
    assert [[]]+load('tree')['nodes']==nodes
    U=Matrix()
    old=[];cnt=0
    for m in range(3):
        rr,covers,edges=load('block%d'%m)
        assert len(rr)==len(covers)
        seen=set(specs(m))
        assert len(seen)==len(edges) and all(tuple(d) in seen for d in rr)
        V=[trial(d)for d in rr]
        for u,c in zip(V,covers):
            if c is None:
                for j,v in enumerate(states):
                    if profile(u)!=profile(v):continue
                    M=iso(u,v)
                    if M:
                        verify_map(u,v,M)
                        print('exception maps to state',j)
                        cnt+=1
                        break
                else:raise ValueError('missing cover')
            else:check(u,U,c)
        ref=old+V if m==2 else V
        for d,(ix,gen) in zip(specs(m),edges,strict=True):
            assert type(ix)==int and 0<=ix<len(ref)
            verify_map(trial(d),ref[ix],expand(gen))
        old.extend(V)
        print('block',m,'vectors',len(V),'branches',len(edges),flush=True)
    assert len(old)==4682 and cnt==3
    B=[[token(k) for k in b]for b in paircols()]
    for c,(p,s) in zip(load('extra'),product(range(1,64),(1,-1)),strict=True):
        v=project(extra,p,s);d=c[0];assert sign(d)>0 and sign(v[0])>0
        z=[O]*16
        for j,a,b in c[1:]:
            assert all(type(k)==int for k in (j,a,b)) and 0<=j<len(B) and sign((a,b))>=0
            z=[add(x,prod((a,b),y)) for x,y in zip(z,B[j])]
        assert z[1:]==[prod(d,y) for y in v[1:]] and sign(sub(prod(d,v[0]),z[0]))>=0
    print('new projections 126, fresh one-site steps 126, two-site branches 26460')
    with open('states.inc','w') as out:
        print('{',file=out)
        for u in states:print('{'+','.join('{%d,%d}'%z for z in u)+'},',file=out)
        print('}',file=out)
if __name__=='__main__':run()
