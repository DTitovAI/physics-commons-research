"""Audit shipped certificates from their serialized data, without importing the generator."""
from pathlib import Path
from collections import Counter
import json,re
base=Path(__file__).resolve().parent
folder=base/'submission'
alphabet='ABCDEFG'
def read(name):
    return json.loads((folder/name).read_text())


def labels(n,side):
    return [sum(1<<j for j,t in enumerate(side) if t & (1<<p)) for p in range(n+1)]


def mapping(n,l,r,path):
    width=(len(r)+7)//8
    raw=path.read_bytes()
    assert len(raw)==width*(1<<len(l))
    f=[int.from_bytes(raw[j:j+width],'little') for j in range(0,len(raw),width)]
    assert max(f)<(1<<len(r))
    src,dst=labels(n,l),labels(n,r)
    assert len(set(src))==n+1 and [f[t] for t in src]==dst
    assert all((f[i]^f[i^(1<<j)]).bit_count()<=1 for i in range(len(f)) for j in range(len(l)))
    return len(l)*len(f)//2


def rank(n,L,R,rows):
    # Byte j holds weight on shore j. For total W < 127, its complement
    # changes parity exactly when W is odd and the shore exceeds W/2.
    m=1<<n
    ones=((1<<(8*m))-1)//255
    mask=[(ones//(1+(1<<(8<<i))))<<(8<<i) for i in range(n)]
    digits=bytes.maketrans(bytes([0,1]),b'01')
    piv={}
    for w in rows:
        W=sum(w)
        assert 0<W<127 and min(w)>=0 and len(w)==n+1
        x=sum(v*z for v,z in zip(w,mask) if v)
        data=x.to_bytes(m,'little')
        def value(g):
            return min(data[g], W-data[g])
        assert sum(map(value,L))==sum(map(value,R))
        z=x & ones
        if W%2:
            z ^= ((x+(127-W//2)*ones)>>7)&ones
        y=int(z.to_bytes(m,'big').translate(digits),2)
        if len(piv)<2 or n<=7:
            # Direct check of both packed operations on actual subsets.
            for g in range(m):
                a=sum(v for j,v in enumerate(w) if g>>j & 1)
                assert data[g]==a and ((y>>g)&1)==(min(a,W-a)%2)
        while y:
            k=y.bit_length()
            if k not in piv:
                piv[k]=y
                break
            y^=piv[k]
        assert y
    assert len(piv)==m-2
    return len(piv)


def odd():
    def region(s):
        return sum(1<<alphabet.index(i) for i in s)
    # Reconstruct the text of both sides, including multiplicities.
    doc=(base/'proof.md').read_text().split('~~~text')[1].split('~~~')[0]
    lines=[r.strip().split() for r in doc.splitlines() if r.strip()]
    assert len(lines)==10
    start=['BCD CDE ADE ABCE ABCF ABEF','BC CD DE AE ABCDE ABF ABCEF']
    seeds=[(0,'A','D','BC'),(2,'A','C','DE'),(2,'A','D','CF'),(3,'A','B','DF'),(3,'A','D','BC')]
    def calc(j):
        p,x,y,d=seeds[j]
        c=Counter()
        for h,row in enumerate(start):
            for s in row.split():
                g=region(s)
                if g>>(p)&1:
                    g=63^(g^(1<<p))
                c[g]+=1-2*h
        for i in range(8):
            g=d+''.join(t for k,t in enumerate([x,y,'G']) if i>>k&1)
            c[region(g)]+=(-1)**i.bit_count()
        return {g:k for g,k in c.items() if k}
    items=read('facets.json')['facets']
    assert len(items)==5
    for j,v in enumerate(items):
        l,r=([region(s) for s,t in v[h] for _ in range(t)] for h in ('lhs','rhs'))
        for k,side in enumerate((l,r)):
            assert Counter(side)==Counter(map(region,lines[2*j+k][1:]))
        c=Counter(l)
        c.subtract(r)
        assert c==Counter(calc(j))
        if j==1:
            rec=json.loads((base/'triple.json').read_text())
            for k,side in enumerate((l,r)):
                a=list(rec[['core_left','core_right'][k]])
                for x,y,d in rec['paths']:
                    a.extend([y&~x,x&~y] if k else [x,y])
                assert Counter(min(g,255-g) for g in a)==Counter(side)
        edges=mapping(7,l,r,folder/v['map_file'])
        weights=[]
        for graph in read(v['graphs_file'])['graphs']:
            data={q:w for p,q,w in graph if p=='s'}
            assert len(data)==len(graph)
            weights.append([data.get(t,0) for t in alphabet+'O'])
        print(v['name'],'text and construction match, edges',edges,'binary rank',rank(7,l,r,weights))


def even():
    spec=read('family.json')
    assert [x['N'] for x in spec['instances']]==[6,8,10,12,14]
    for inst in spec['instances']:
        n=inst['N']
        k=n//2-1
        def val(t,i=0):
            return sum(a*{'c':1,'N':n,'h':n//2,'i':i}[v] for v,a in t.items())
        def expand(terms):
            for term in terms:
                for key,start,stop in term.get('sum',[['i',{},{}]]):
                    for i in range(val(start),val(stop)+1):
                        col=0
                        for part in term['region']:
                            begin=val(part['start'],i)
                            for j in range(val(part['count'],i)):
                                bit=1<<((begin+j)%n)
                                assert not col&bit
                                col|=bit
                        yield col
        l,r=[list(expand(spec[u])) for u in ('lhs','rhs')]
        def cyc(i,s):
            return sum(1<<((i+j)%(n-1)) for j in range(s))
        d,x,y,z=(1<<k)-1,1<<k,1<<(n-2),1<<(n-1)
        assert l==[cyc(i,k+1) for i in range(1,2*k)]+[d|x|y,d|x|z,d|y|z]
        assert r==[cyc(i,k) for i in range(1,2*k+1)]+[z-1,d|z,d|x|y|z]
        edges=mapping(n,l,r,folder/inst['map_file'])
        stars=[t['star'] for t in read(inst['witness_file'])['witnesses']]
        print(n,'formula matches, edges',edges,'binary rank',rank(n,l,r,stars),flush=True)


def negative_control():
    import triple as t
    old=t.f[0]
    t.f[0] ^= 7
    try:
        t.check_box()
    except AssertionError:
        print('mutated table rejected')
    else:
        raise AssertionError('mutation survived')
    finally:
        t.f[0]=old


if __name__=='__main__':
    assert __debug__
    negative_control()
    if (folder/'family.json').is_file():
        even()
    else:
        odd()
