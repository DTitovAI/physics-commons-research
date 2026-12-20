"""Build both optimizers, then independently route all original Pauli words."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from fractions import Fraction as F

D=30**6
root=Path(__file__).resolve().parent
def compile_run(src):
    with TemporaryDirectory() as tmp:
        target=Path(tmp)/'run'
        subprocess.run(['c++','-O3','-std=c++17',str(root/src),'-o',str(target)],check=True)
        return subprocess.check_output([str(target)],text=True)

def pauli(x,i):
    return (x//4**i)%4
def sym(x,y):
    assert 0<=x<4096 and 0<=y<4096
    return sum(1 for i in range(6) if pauli(x,i) and pauli(y,i)
               and pauli(x,i)!=pauli(y,i))%2
def expand(data,base=27,num=11):
    D=(base+3)**6
    rows=[v.split() for v in data.splitlines() if v.startswith('leaf ')]
    assert len(rows)==64
    vertices=[tuple(map(int,v.split()[1:])) for v in data.splitlines() if v.startswith('v ')]
    assert len(vertices)==num and vertices[0]==(0,0) and vertices[-1][0]==D
    for (x,y),(r,s),(u,v) in zip(vertices,vertices[1:],vertices[2:]):
        assert x<r<u and (s-y)*(u-r)>(v-s)*(r-x)
    pairs=[]
    for tag in ('-1','1'):
        tree,leaves={},{}
        for row in rows:
            if row[1]!=tag: continue
            path=row[2]
            assert len(path)==5 and set(path)<=set('01') and path not in leaves
            seq=list(map(int,row[3:]))
            assert len(seq)==13
            X,Z,C,accept=seq[5:9]
            span={0}
            for k,h in enumerate(seq[:5]):
                assert tree.setdefault(path[:k],h)==h and h not in span
                assert all(sym(h,l)==0 for l in span)
                assert sym(h,X)==sym(h,Z)==0 and sym(h,C)==int(path[k])
                span|={e^h for e in span}
            assert len(span)==32 and sym(X,Z)==1 and accept in (0,1)
            leaves[path]=(X,Z,C,accept,seq[9:],[0]*4)
        assert len(tree)==31 and len(leaves)==32
        for path in leaves:
            prefix=path[:4]
            assert leaves[prefix+'0'][:2]==leaves[prefix+'1'][:2]
        for e in range(4096):
            path=''
            while len(path)<5:
                path+=str(sym(e,tree[path]))
            X,Z,C,accept,w,seen=leaves[path]
            seen[sym(e^C,Z)+2*sym(e^C,X)]+=base**sum(pauli(e,i)==0 for i in range(6))
        p=j=cnt=total=0
        for _,_,_,accept,w,seen in leaves.values():
            assert w==seen and w[0]==max(w)
            total+=sum(w)
            if accept:
                p+=sum(w);j+=w[0];cnt+=1
        assert total==D and (p,j) in vertices
        pairs.append((p,j))
    return vertices,pairs

def run():
    data=compile_run('frontier.cpp')
    assert data==(root/'policies.txt').read_text()
    vertices,ends=expand(data)
    print('Upper vertices',len(vertices),'and both trees regenerated')
    print('All 4096 inputs routed in each policy, 64 leaf distributions verified')
    print('Final frames available before the last syndrome in all 32 sibling pairs')
    a,b=ends
    assert a==(679704704,674782528) and b==(688746304,681410720)
    print('Endpoint counts',a,b)
    r=F(b[1]-a[1],b[0]-a[0])
    support=lambda z:r.denominator*z[1]-r.numerator*z[0]
    out=compile_run('dual.cpp')
    print(out,end='')
    value=int(out.split()[-1])
    assert r==F(207131,282550) and value==support(a)==support(b)==max(map(support,vertices))
    assert value==49871888242176
    t=F(99,100)
    s=lambda x:x[1]-t*x[0]
    assert s(a)>0>s(b)
    q=s(a)/(s(a)-s(b))
    P,J=[((1-q)*x+q*y)/D for x,y in zip(a,b)]
    assert J==t*P and value/(D*(t*r.denominator-r.numerator))==P
    assert P==F(74214119408,78750984375)
    print('Mixture',1-q,q)
    print('P',P,'J',J,'J/P',J/P)
    # Negative control: corrupt just a leaf mass.
    bad=data.replace('387960384 163520 163520 163520','387960385 163520 163520 163520',1)
    try:
        expand(bad)
    except AssertionError:
        print('Perturbed leaf correctly rejected')
    else:
        raise RuntimeError('Missing negative control')
if __name__=='__main__':
    assert __debug__
    run()
