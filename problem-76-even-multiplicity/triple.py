"""Check the simultaneous paths using only the Python standard library."""
from pathlib import Path
from itertools import product
from collections import Counter
import json
from stars import labels, check_map

root = Path(__file__).resolve().parent
z = json.loads((root/'triple.json').read_text())
n = z['n']
assert n in (7,8)
L,R,paths,f = (z[k] for k in ['core_left','core_right','paths','table'])
h = len(L)
w = 1 << h
E = {(0,1),(0,2),(1,3),(2,3),(1,4),(2,4)}


def row_type(p, x, y):
    return ((x >> p) & 1) + 2*((y >> p) & 1)


def check_box():
    assert len(R)==h+1 and len(paths)==3 and len(f)==125*w
    assert all(0 <= u < 128*w for u in f)
    active = set()
    for x,y,d in paths:
        assert (x & y).bit_count()==1 and (x ^ y) >> d & 1
        assert x & ~y and y & ~x and (x | y) < (2<<n)-1
        active.update(((x & y).bit_length()-1,d))
    assert len(active)==6
    checks = 0
    for i,u in enumerate(f):
        for j in range(h):
            if i>>j & 1:
                assert (u^f[i-(1<<j)]).bit_count() <= 1
                checks += 1
        for j in range(3):
            step = w*5**j
            for a,b in E:
                if i//step % 5 == a:
                    assert (u^f[i+step*(b-a)]).bit_count() <= 1
                    checks += 1
    assert checks == 125*w*h//2+3*6*25*w
    for p in range(n+1):
        for clone in [-1]+[j for j,(_,_,d) in enumerate(paths) if p==d]:
            u,v = labels(n,L)[p],labels(n,R)[p]
            for j,(x,y,_) in enumerate(paths):
                q = 3 if j==clone else (4,2,1,0)[row_type(p,x,y)]
                u += w*5**j*q
                v += (q%4) << (h+1+2*j)
            assert f[u]==v
    print('finite map',len(f),'states',checks,'edges',n+4,'prescribed rows')


def sides(abc):
    # The first copy of each v retains its old index.
    parents = [(i,-1,0) for i in range(n+1)]
    for j,(x,y,d) in enumerate(paths):
        v = (x & y).bit_length()-1
        for i in range(1,abc[j]+1):
            parents.extend([(v,j,i),(d,j,i)])
    data = [[],[]]
    for p,j0,i in parents:
        words = []
        for j,(x,y,d) in enumerate(paths):
            s = abc[j]+1
            mode = row_type(p,x,y)
            if mode==3:
                t = i if j==j0 else 0
                word = '10'*t+'11'+'01'*(s-1-t)
            elif j==j0:
                word = '01'*i+'10'*(s-i)
            else:
                word = ('00','10','01')[mode]*s
            words.append(word)
        for r,core in enumerate((L,R)):
            line = [a>>p & 1 for a in core]
            for word in words:
                line.extend(int(t)^int(r and '1' in word) for t in word)
            data[r].append(line)
    return [[sum(a<<p for p,a in enumerate(col)) for col in zip(*rows)] for rows in data]


def image(i,abc):
    key = i%w
    i >>= h
    ans,offset = 0,h+1
    for j,t in enumerate(abc):
        m = 2*t+2
        seq = format(i%(1<<m),'0%db'%m)[::-1]
        i >>= m
        if '1' in seq:
            state = seq.index('1')%2 + 2*(seq[::-1].index('1')%2)
            start = seq.index('1')+1
            for run in seq.strip('0').split('1')[1:-1]:
                if len(run)%2:
                    ans |= 1 << (offset+start)
                start += len(run)+1
        else:
            state = 4
        key += state*w*5**j
        offset += m
    v = f[key]
    ans |= v%(2*w)
    v >>= h+1
    offset = h+1
    for t in abc:
        ans |= (v&1)<<offset | (v>>1 & 1)<<(offset+2*t+1)
        v >>= 2
        offset += 2*t+2
    return ans


def profile(abc):
    T = sum(abc)
    m = n+1+2*T
    l,r = sides(abc)
    assert len(l)==n+2*T and len(r)==len(l)+1
    assert all(0<g<(1<<m)-1 for g in l+r)
    assert not set(l).intersection(r+[(1<<m)-1-g for g in r])
    u,v = labels(m-1,l),labels(m-1,r)
    assert len(set(u))==m
    if T<=6:
        assert all((i^j).bit_count()==(k^z).bit_count()
                   for i,k in zip(u,v) for j,z in zip(u,v))
    if T<=2:
        tab = [image(i,abc) for i in range(1<<len(l))]
        check_map(m-1,l,r,tab)
    if n==7:
        # Positive deficits from half the terminal count.
        return tuple(sorted(d for g in l if (d:=4+T-min(g.bit_count(),m-g.bit_count()))))
    return tuple(sorted(min(g.bit_count(),m-g.bit_count()) for g in r))


def closed(abc):
    a,b,c = abc
    T = a+b+c
    if n==7:
        return tuple(sorted([c+1]*(b+1)+([a]*(c+1) if a else [])))
    return tuple(sorted([2+b,2+a+b,3+c]+[4+T]*(a+b+2)+
                        [3+T]*(a+c+2)+[2+T]*(b+1)+[4+a+c]*(c+1)))


def check_counts():
    for T in list(range(12))+[46]:
        seen = set()
        for a in range(T+1):
            for b in range(T-a+1):
                c = T-a-b
                x = closed((a,b,c))
                if T<=11:
                    assert profile((a,b,c))==x
                if (a if n==7 else b)>0 or 2*c>=T:
                    assert x not in seen
                    seen.add(x)
        assert len(seen)==T*(T+1)//2+T//2+1
        print('N',n+2*T,'selected distinct signatures',len(seen))


if __name__=='__main__':
    assert __debug__
    check_box()
    check_counts()
