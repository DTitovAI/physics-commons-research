"""Verify the finite closure without an LP solver or numerical tolerances."""
from reduce3 import *
import array
def load(name):
    return json.loads(Path(name+'.json').read_text())
class Matrix:
    def __init__(self):
        self.v=memoryview(Path('basis.i8').read_bytes()).cast('b')
        assert len(self.v)==665240*64
    def __len__(self):return len(self.v)//64
    def __getitem__(self,i):return self.v[64*i:64*(i+1)]
def test3():
    B=Matrix();tree=load('tree');nc=0;bd=0
    assert tree['nodes'][:2]==[[56,1],[56,-1]]
    assert len(set(map(tuple,tree['nodes'])))==len(tree['nodes'])
    base=load('base');assert len(base)==4
    for c,(p,s)in zip(base,product((8,24),(1,-1))):check(advance(root(),p,s),B,c)
    assert len(tree['paths'])==len(tree['covers'])
    for path in tree['nodes']+tree['paths']:
        assert len(path)%2==0 and all(type(j)==int and 1<=j<64 for j in path[::2]) and all(s in (1,-1)for s in path[1::2])
    vv=[state(path)for path in tree['paths']]
    for v,path,c in zip(vv,tree['paths'],tree['covers']):
        if c is None:assert path in tree['nodes']
        else:bd+=check(v,B,c);nc+=1
    e=iter(tree['edges']);counts=[];seen=set()
    for path in tree['nodes']:
        u=state(path);n=0
        for p,s in product(range(1,64),(1,-1)):
            ix,M=next(e);assert 0<=ix<len(vv) and all(type(j)==int for j in M)
            seen.add(ix);v=advance(u,p,s)
            verify_map(v,vv[ix],M)
            n+=int(tree['covers'][ix] is None)
        counts.append(n)
    assert not list(e) and len(seen)==len(vv)
    print('base',len(base),'extra states',len(tree['nodes']),'transitions',len(tree['edges']),'representatives',len(vv),'covers',nc,'saturated covers',bd,'transfers to extra states',counts)
    return tree
def test2(tree):
    B=paircols();col=[[token(l) for l in b]for b in B];covers=load('pairs');it=iter(covers)
    for p in range(1,64):
        f=frame(p)
        for i,j in product(range(16),repeat=2):
            x,s=f[i];y,r=f[j];z,e=f[i^j]
            assert z==x^y and (F[x][y]-pf(i,j))%4==1-s*r*e
    for u in projected(tree):
        c=next(it);d=c[0];assert sign(d)>0
        v=[O]*16
        for j,a,b in c[1:]:
            assert all(type(k)==int for k in (j,a,b)) and 0<=j<len(B) and sign((a,b))>=0
            for k,t in enumerate(col[j]):v[k]=add(v[k],prod(t,(a,b)))
        assert v[1:]==[prod(d,t)for t in u[1:]] and sign(sub(prod(d,u[0]),v[0]))>=0
    assert not list(it)
    print('three-to-two covers',len(covers),'pair columns',len(B))
if __name__=='__main__':test2(test3())
