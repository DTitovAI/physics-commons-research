"""Regenerate the support lists, then check the separating rows. Python >=3.10."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from hashlib import sha256
import json, os
from pathlib import Path
import subprocess, sys, tempfile
if not __debug__:raise SystemExit("Run with assertions enabled")
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from perm import parse,normal

def parts():
    for k,s,h in product(range(6,10),range(2),range(2)):
        n=12 if (k,s,h)==(9,0,0) else 1
        for j in range(n):yield k,s,h,j,n

def name(t):
    k,s,h,j,n=t
    return 'wide-%d%d%d-%d'%(k,s,h,j)
def generate(directory,workers):
    exe=directory/'enumerate'
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',str(base/'search.cpp'),'-o',str(exe)],check=True)
    def generate_one(t):
        k,s,h,j,n=t
        p=directory/name(t)
        with p.with_suffix('.log').open('w') as out:
            subprocess.run([str(exe),str(k),str(s),str(h),str(p.with_suffix('.txt')),str(j),str(n)],stdout=out,check=True)
    with ThreadPoolExecutor(workers) as pool:
        list(pool.map(generate_one,parts()))

def test_row(k,L,R,row):
    full=(1<<k)-1
    assert all(type(m)==type(c)==int and 0<m<full and
               (m.bit_count()==2 or (m.bit_count()==4 and c<0)) for m,c in row)
    def value(t):
        return sum(c*min((m&t).bit_count(),(m&~t).bit_count()) for m,c in row)
    forced=[value(t) for t in L]+[-value(t) for t in R]
    assert min(forced)>=0 and max(forced)>0
    extra=0
    for v in range(1,1<<(k-1)):
        if all(v&f and v&~f and f&~v and (v|f)!=full for f in L):
            assert value(v)<=0
            extra+=1
    return extra
def verify(directory):
    data=json.loads((base/'separators.json').read_text())
    cert={(k,tuple(l),tuple(r)):z for k,l,r,z in data}
    assert len(cert)==len(data)
    supports={k:set() for k in range(6,10)}
    seen=set()
    groups=Counter()
    tickets={}
    for t in parts():
        k,s,h,j,n=t
        p=directory/name(t)
        last=p.with_suffix('.log').read_text().splitlines()[-1].split()
        assert last[:6]==['end',str(k),'small',str(s),'hex',str(h)]
        assert last[12:13]==['tickets'] and last[14:15]==['supports']
        assert tickets.setdefault((k,s,h),last[13])==last[13]
        raw=p.with_suffix('.txt').read_text().splitlines()
        assert len(raw)==int(last[-1])
        for line in raw:
            kk,L,R=parse(line)
            assert kk==k and 1<=len(L)<=26 and (len(L)<=6)==bool(s)
            assert len(L)<=len(R)<=2*len(L)
            assert all(0<x<(1<<(k-1)) for x in L+R)
            assert len(set(L+R))==len(L+R)
            supports[k].add((L,R))
    for k,items in supports.items():
        for l,r in sorted(items):
            key=normal(k,l,r)
            assert key in cert
            if key in seen:continue
            seen.add(key)
            row=cert[key]
            groups[k,'additional']+=test_row(*key,row)
            groups[k,'stars' if any(q.bit_count()==4 for q,c in row) else 'pairs']+=1
        digest=sha256()
        for l,r in sorted(items):digest.update((str((l,r))+'\n').encode())
        print('K',k,'supports',len(items),'pair-only rows',groups[k,'pairs'],
              'star-assisted rows',groups[k,'stars'],'inactive columns',groups[k,'additional'])
        print('support digest',digest.hexdigest())
    assert seen==set(cert)
    print('All',len(seen),'integer separators passed.')
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--jobs',type=int,default=1)
    ap.add_argument('--from-dir',type=Path,help='Reuse existing output streams. This skips the search.')
    args=ap.parse_args()
    if args.from_dir is None:
        with tempfile.TemporaryDirectory() as folder:
            d=Path(folder)
            generate(d,args.jobs)
            verify(d)
    else:verify(args.from_dir)

