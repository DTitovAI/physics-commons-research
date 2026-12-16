"""Rebuild the layer search, verify the shell in the original coordinates and count failures."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,os
if not __debug__:
    raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent

def q(b,x,y):
    return 180*b+6*(x%30)+y%6
def mask(items):
    return sum(1<<i for i in items)
def bits(x):
    while x:
        y=x&-x
        yield y.bit_length()-1
        x^=y
def translate(x,a,b):
    return mask(q(i//180,i%180//6+a,i%6+b) for i in bits(x))
def dual(x):
    return mask(q(1-i//180,-(i%180//6),-i%6) for i in bits(x))
def pivots(rows):
    p={}
    for w in rows:
        while w:
            j=w.bit_length()-1
            if j not in p:
                p[j]=w
                break
            w^=p[j]
    return [p[i] for i in sorted(p,reverse=True)]
def reduce_x(w):
    for v in px:
        if (w>>(v.bit_length()-1))&1:
            w^=v
    return w
xc=mask([54,1,2,183,330,336])
X=[translate(xc,a,b) for a in range(30) for b in range(6)]
Z=list(map(dual,X))
px=pivots(X)
assert len(px)==len(pivots(Z))==174 and not any((x&z).bit_count()%2 for x in X for z in Z)
def qi(t,k):
    b,k=divmod(k,36)
    r,j=divmod(k,6)
    return q(b,next(i for i in range(30)if i%5==(t+b)%5 and i%6==(r-2-b)%6),j)
# Check every column against the two adjacent syndrome maps in the text.
def check_layers():
    def pt(x,y):
        return 1<<(6*(x%6)+y%6)
    nums=set()
    for t in range(5):
        for k in range(72):
            r,j=divmod(k%36,6)
            ix=qi(t,k)
            nums.add(ix)
            if k<36:
                s,f=pt(r-2,j+3)^pt(r-1,j),pt(r,j)
            else:
                s,f=pt(r,j),pt(r-3,j+1)^pt(r-3,j+2)
            pred={i for i in range(180) if ((i//6)%5==t and (s>>(i%36))&1)
                  or ((i//6)%5==(t+1)%5 and (f>>(i%36))&1)}
            # Z is indexed by the negative of the X row label.
            assert pred=={q(0,-(i//6),-i%6) for i,z in enumerate(Z) if z>>ix&1}
    assert len(nums)==360

def extract(lines,full):
    canonical={}
    for line in lines.splitlines():
        fields=list(map(int,line.split()))
        assert len(fields)==10 and all(0<=v<1<<36 for v in fields)
        x=mask(qi(t//2,t%2*36+j)for t,v in enumerate(fields)for j in bits(v))
        assert x.bit_count()==24 and reduce_x(x)
        assert all((x&z).bit_count()%2==0 for z in Z)
        shifts={translate(x,a,b) for a in range(30) for b in range(6)}
        canonical[min(shifts)]=shifts
    reps=sorted(canonical)
    words=sorted(set.union(*canonical.values()))
    assert len(words)==28590 and len(reps)==161
    if full:assert len(lines.splitlines())*5==len(words)
    return reps,words
def classes_and_counts(reps,words,program):
    c={w:reduce_x(w) for w in words}
    assert all(c.values())
    hist=Counter(Counter(c.values()).values())
    assert hist=={5:12,10:36,25:144,30:27,40:144,500:36}
    assert not set(map(dual,words)).intersection(words)
    # For a mixed minimum support, even a stabilizer component would have
    # to be entirely contained in a pure minimum support.
    restricted=Counter()
    for x in reps:
        rz=len(pivots([x&z for z in X]))
        restricted[rz]+=1
    assert restricted=={24:161}
    print('Rank of X checks restricted to X minimum supports (orbits)',sorted(restricted.items()))
    print('X shell',len(words),'orbits',len(reps),'cosets',len(set(c.values())))
    print('Coset sizes',sorted(hist.items()))
    src=[]
    multi=Counter()
    for x in reps:
        m=len({translate(x,a,b) for a in range(30) for b in range(6)})
        indices=list(bits(x))
        def small(w):
            return mask(i for i,j in enumerate(indices) if w>>j&1)
        neighbor=[]
        skip={}
        for y in words:
            z=x&y
            if x==y or z.bit_count()<12:continue
            neighbor.append(small(z))
            if c[x]==c[y]:continue
            assert z.bit_count()==12 and (x^y) in c
            if z<(x^z) or z in skip:continue
            f=x^z
            # The union of the closed neighborhoods of the two endpoints.
            errors={u^p for p in [z,f] for u in words if (p&u)==p}
            assert all(t.bit_count()==12 for t in errors)
            assert all(not any(((t^z)&r).bit_count()%2 for r in Z) for t in errors)
            sizes=tuple(sorted(Counter(reduce_x(t) for t in errors).values()))
            assert len(sizes)>=3
            multi[sizes]+=m
            skip[z]=sizes
        src.append(' '.join(map(str,[m,len(neighbor),*neighbor,len(skip),*map(small,skip)])))
    text=subprocess.check_output([program],text=True,input='\n'.join(src)+'\n')
    rows=text.strip().splitlines()
    assert rows[0]=='multi '+str(sum(multi.values()))
    sy=Counter()
    for line in rows[1:-1]:
        a,b,e,n=map(int,line.split())
        assert e==a*b*n
        sy[a,b]+=n
    for groups,n in multi.items():
        edges=sum(a*b for a,b in combinations(groups,2))
        assert n%edges==0
        sy[groups]+=n//edges
    assert sy[1,1,1]==360 and sy[1,1,4]==720
    failure=ambiguous=edges=0
    random=Fraction(0)
    for g,n in sorted(sy.items()):
        failure+=n*(sum(g)-max(g))
        ambiguous+=n*sum(g)
        random+=n*(sum(g)-Fraction(sum(t*t for t in g),sum(g)))
        edges+=n*sum(a*b for a,b in combinations(g,2))
    assert 2*edges==comb(24,12)*len(words)
    print('Edges',edges,'syndromes',sum(sy.values()),'ambiguous patterns',ambiguous)
    assert random==Fraction(9455187535251074,323323)
    assert sum(sy.values())==25285157400
    print('ML',failure,'uniform minimum-pattern tie',random)
    print('Symmetric depolarization coefficient',Fraction(2*failure,3**12))
    assert failure==26528785860 and ambiguous==61962447120
    return ''.join(' '.join(map(str,k))+' : '+str(v)+'\n' for k,v in sorted(sy.items()))
def compare(name,output):
    p=base/name
    assert p.read_text()==output
def main():
    full='--full' in sys.argv
    check_layers()
    with TemporaryDirectory() as tmp:
        def build(n):
            exe=Path(tmp)/n
            subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',base/(n+'.cpp'),'-o',exe],check=True)
            return exe
        enum=build('layers')
        counter=build('ties')
        res=subprocess.run([enum]+(['--full'] if full else []),capture_output=True,text=True,check=True)
        print(res.stderr.rstrip(),flush=True)
        if full:
            by_weight={int(a[1]):(int(a[3]),int(a[5])) for row in res.stderr.splitlines() if row.startswith('weight ') for a in [row.split()]}
            assert by_weight=={0:(1,0),6:(180,0),10:(1080,0),12:(15390,0),14:(9720,0),16:(182340,0),18:(940380,0),20:(2166120,0),22:(15968340,0),24:(59694795,28590)}
        reps,words=extract(res.stdout,full)
        report=classes_and_counts(reps,words,counter)
        compare('syndromes.txt',report)
        compare('orbits.txt',''.join(' '.join(map(str,bits(v)))+'\n' for v in reps))
        upper=(base/'submission/logical.txt').read_text().split()
        assert upper[0]=='X' and list(map(int,upper[1:]))==list(bits(reps[0]))
        print('All checks passed.')
if __name__=='__main__':main()
