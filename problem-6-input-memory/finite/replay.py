"""Check table identity, scan coverage, output consistency and near-boundary examples.
This supplements the C++ exhaustions. It does not rerun the bulk inequalities.
"""
import argparse
import hashlib
import json
from pathlib import Path
from functools import cmp_to_key, cache

if not __debug__:
    raise RuntimeError("Run without -O")
base=Path(__file__).resolve().parent
expected={
 9:(3132,"57f6ef1769d7fc20114e1c9a996c23523b90e36635e051f95e81f1a09e354f5f"),
 10:(40457,"115b53faf9069946fb8760315f4acc5f0ff33e8a8f2f524a7fd7677a5bb9bcbc"),
 11:(1274068,"29819a32b6473ffde7d809285c84c9de6f15e9327f1c408668bfa942dc7deb0a")
}

def sign(x):
    a,b=x
    if a==0 or b==0 or a*b>0:
        return (a+b>0)-(a+b<0)
    return 1 if (a>0)==(a*a>7*b*b) else -1

def times(x,y):
    a,b=x
    c,d=y
    return (a*c+7*b*d,a*d+b*c)
def sub(x,y):
    return x[0]-y[0],x[1]-y[1]
def compare(x,y):
    return sign(sub(times(x[0],y[1]),times(y[0],x[1])))

def ratio(vals):
    D,*coords=vals
    assert sign(D)>0
    a,b,c=sorted([(x[0]*sign(x),x[1]*sign(x)) for x in coords],
                 key=cmp_to_key(lambda x,y:sign(sub(x,y))))
    y=times(a,(-2,1))
    return ((y[0]+b[0]+c[0],y[1]+b[1]+c[1]),D)

# Full generator multiplication in the Pauli alphabet I=0,X=1,Z=2,Y=3.
# Local product letter is XOR and the phase exponent is a power of i.
phase=((0,0,0,0),(0,0,-1,1),(0,1,0,-1),(0,-1,1,0))
@cache
def group(g):
    N=ord(g[0])-63
    bits=iter(''.join(f'{ord(c)-63:06b}' for c in g[1:]))
    generators=[[0]*N for _ in range(N)]
    for j in range(N):
        generators[j][j]=1
        for i in range(j):
            if next(bits)=='1':
                generators[i][j]=generators[j][i]=2
    assert all(b=='0' for b in bits)
    acc=[((0,)*N,0)]
    for G in generators:
        acc+=[(tuple(x^y for x,y in zip(v,G)),(p+sum(phase[x][y] for x,y in zip(v,G)))%4)
              for v,p in acc]
    assert len(acc)==1<<N and all(p in (0,2) for _,p in acc)
    return generators,acc

def contract(g,r,b,c,joint):
    G,words=group(g)
    N=len(G)
    assert 0<=r<N
    pivot=G[r].index(2)
    if not joint:
        order=[i for i in range(N) if i not in (r,pivot)]
        assert 0<=b<1<<(N-2) and 0<=c<1<<(N-2)
        b,c=(sum(((v>>i)&1)<<j for i,j in enumerate(order)) for v in (b,c))
    else:
        assert 0<=b<1<<N and 0<=c<1<<(N-1) and not b & ((1<<r)|(1<<pivot))
        assert N%2 or bin(c).count("1")%2==0
    val=[[0,0] for _ in range(4)]
    for v,p in words:
        flips=sum(((b>>i)&1) for i,x in enumerate(v) if x in (1,3))
        flips+=sum(((c>>i)&1) for i,x in enumerate(v) if x==3)
        e=v.count(0)-int(v[r]==0)
        val[v[r]][e%2]+=(-1)**(p//2+flips)*7**(e//2)
    return tuple(tuple(x) for x in val)

def check(n, files, table, joint):
    observed={}
    totals=dict(tested=0,fallback=0,equal=0,outside=0)
    if joint:
        totals["slow"]=0
    end=0
    intervals=0
    for path in files:
        lines=path.read_text().splitlines()
        s=dict(p.split('=',1) for p in lines[-1].split())
        assert int(s['n'])==n and s['rows'][0]=='[' and s['rows'][-1]==')'
        lo,hi=map(int,s['rows'][1:-1].split(','))
        assert end==lo<hi<=len(table) and hi-lo==int(s['classes'])
        assert int(s['tested'])==(hi-lo)*(n+1)*4**(n-1)*(2 if joint and n%2==0 else 1)
        for key in totals:
            totals[key]+=int(s[key])
        end=hi
        seg=[0,0,0,0]
        start=lo
        local={}
        ties=outs=0
        for l in lines[:-1]:
            fields=l.split()
            if fields[0]=='segment':
                assert joint and len(fields)==7
                u,v,*cnt=map(int,fields[1:])
                assert start==u<v==min(hi,start+10000)
                assert all(x>=0 for x in cnt) and cnt[0]>=cnt[1]>=cnt[2]+cnt[3]
                seg=[a+b for a,b in zip(seg,cnt)]
                start=v
                intervals+=1
                continue
            assert fields[0]=='candidate' and len(fields)==16
            row=int(fields[1])
            g=fields[2]
            r,b,c,e,f,*vals=map(int,fields[3:])
            assert lo<=row<hi and row not in observed and table[row].decode('ascii')==g
            assert e>=0 and f>=0
            ties+=e
            outs+=f
            z=contract(g,r,b,c,joint)
            assert [h for pair in z for h in pair]==vals
            arg=ratio(z)
            assert compare(arg,((255,0),(256,0)))>=0
            assert compare(arg,((1,0),(1,0)))==(1 if f else 0 if e else -1)
            local[row]=observed[row]=arg
        assert ties==int(s['equal']) and outs==int(s['outside'])
        if joint:
            assert start==hi and seg==[int(s[k]) for k in ('slow','fallback','equal','outside')]
        if local:
            winner=max(local,key=lambda row:cmp_to_key(compare)(local[row]))
            assert int(s['top_row'])==winner
            assert tuple(tuple(map(int,s[t].split(','))) for t in ('phi_num','phi_den'))==local[winner]
        else:
            assert s['all_below_255_over_256']=='1'
    assert end==len(table)
    assert totals['outside']==0 and totals['equal']==(10 if n==9 else 0)
    best=max(observed,key=lambda i:cmp_to_key(compare)(observed[i]))
    return dict(n=n,classes=end,files=len(files),segments=intervals,
                cross_checked_rows=len(observed),winner=best,ratio=observed[best],**totals),observed

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('tables',type=Path)
    parser.add_argument('--through',type=int,choices=[9,10,11],default=11)
    args=parser.parse_args()
    out={}
    for n in range(9,args.through+1):
        data=(args.tables/f'vncorbits{n+1}.g6').read_bytes()
        size,sha=expected[n]
        assert hashlib.sha256(data).hexdigest()==sha
        tab=data.splitlines()
        assert len(tab)==size and len(set(tab))==size
        files=([base/f'joint{n}.txt'] if n<11 else
               sorted((base/'segments').glob('rows-*.txt'),key=lambda f:int(f.stem.split('-')[1])))
        result, seen=check(n,files,tab,True)
        out[f'joint{n}']=result
        if n<11:
            result2,seen2=check(n,[base/('nine.txt' if n==9 else 'ten.txt')],tab,False)
            assert seen.keys()==seen2.keys() and all(compare(seen[k],seen2[k])==0 for k in seen)
            out[f'fixed{n}']=result2
        else:
            result2,seen2=check(n,[base/'prefix11.txt'],tab[:10000],False)
            assert seen2.keys()=={k for k in seen if k<10000}
            assert all(compare(seen[k],seen2[k])==0 for k in seen2)
            out['fixed11_prefix']=result2
    print(json.dumps(out,indent=2,sort_keys=True))

if __name__=='__main__':
    main()
