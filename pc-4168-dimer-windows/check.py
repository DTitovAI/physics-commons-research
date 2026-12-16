"""Python 3.10+, C++17. Use --full to recompute all seven window certificates."""
from pathlib import Path
from collections import defaultdict
from itertools import combinations,product
from tempfile import TemporaryDirectory
from math import comb
import subprocess,sys

root=Path(__file__).resolve().parent
cases=[(3,3,4),(3,4,5),(3,5,5),(4,4,5),(3,6,6),(4,5,6),(3,7,6)]

def direct(t,closed=False):
    # Whole matching enumeration in coordinates. No frontier compression.
    v=list(product(range(3),range(3),range(t)))
    edge={}
    adj=[[] for _ in v]
    for x,y in combinations(range(len(v)),2):
        if sum(abs(a-b)for a,b in zip(v[x],v[y]))==1:
            e=1<<len(edge)
            edge[x,y]=edge[y,x]=e
            adj[x].append((y,e))
            adj[y].append((x,e))
    group=defaultdict(set)
    def extend(mask,q,h):
        if mask==0:
            group[q].add(h)
            return
        bit=mask&-mask
        i=bit.bit_length()-1
        if not closed and v[i][-1]==t-1:
            extend(mask^bit,q|bit,h)
        for j,e in adj[i]:
            if mask>>j&1:extend(mask^bit^(1<<j),q,h|e)
    extend((1<<len(v))-1,0,0)
    # Enumerate all chordless simple four- and six-cycles in the box graph.
    moves=set()
    def path(w):
        if len(w) in (4,6) and (w[-1],w[0]) in edge:
            if sum((i,j)in edge for i,j in combinations(w,2))==len(w):
                e=[edge[w[i-1],x] for i,x in enumerate(w)]
                moves.add(tuple(sorted((sum(e[::2]),sum(e[1::2])))))
        if len(w)<6:
            for u,_ in adj[w[-1]]:
                if u>w[0] and u not in w:path(w+[u])
    for i in range(len(v)):path([i])
    def count(selected):
        ans=0
        for g in group.values():
            unseen=g.copy()
            while unseen:
                stack=[unseen.pop()]
                ans+=1
                while stack:
                    h=stack.pop()
                    for x,y in selected:
                        if h&x==x or h&y==y:
                            z=h^x^y
                            assert z in g
                            if z in unseen:
                                unseen.remove(z)
                                stack.append(z)
        return ans
    components=count(moves)
    if t==2 and closed:
        plain=count([(x,y)for x,y in moves if x.bit_count()==2])
        assert plain>1
        print('negative control, 3x3x2 square-only components',plain)
    return sum(map(len,group.values())),len(group),components

def main():
    if not __debug__:raise SystemExit('Enable assertions')
    expected=(root/'windows.txt').read_text().splitlines()
    full='--full' in sys.argv
    with TemporaryDirectory() as tmp:
        binary=str(Path(tmp)/'test')
        subprocess.run(['c++','-std=c++17','-O3',str(root/'window.cpp'),'-o',binary],check=True)
        j=0
        for a,b,t in cases:
            batch=expected[j:j+t+1]
            assert batch[-1]=='CERTIFIED %d %d %d'%(a,b,t)
            assert batch[-2].endswith('max 1 new_vs_depth_minus_two 0')
            for k,line in enumerate(batch[:-1],1):
                assert line.startswith(f'{a}x{b} depth {k} ')
                assert int(line.split()[6])==int(k*a*b%2==0)
            if a*b%2==0:
                for row in batch[t-2:t]:
                    fields=row.split()
                    assert int(fields[8])==comb(a*b,a*b//2)
                    assert int(fields[12])==1
            if full or (a*b<=16):
                out=subprocess.check_output([binary,str(a),str(b),'7'],text=True)
                assert out.splitlines()==batch
                print(batch[-1], 'recomputed',flush=True)
            else:
                print(batch[-1], 'record only, use --full to rerun')
            j+=t+1
        assert j==len(expected)
    for t,closed,result in [(1,False,(131,98,99)),(2,False,(2303,126,127)),
                            (3,False,(63957,126,126)),(2,True,(229,1,1)),
                            (4,True,(117805,1,1))]:
        v=direct(t,closed)
        print('whole 3x3',t,'closed' if closed else 'all exits',v)
        assert v==result

if __name__=='__main__':main()
