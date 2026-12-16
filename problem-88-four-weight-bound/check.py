"""Rebuild the cellulations from scratch, check the totals and recheck the maps."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import runpy
from subprocess import run
from tempfile import TemporaryDirectory

base=Path(__file__).resolve().parent
audit=runpy.run_path(str(base/'audit.py'))['report']
# K, hex-only flag -> seeds, prefixes of nine edges, visits, orientable
counts={
 (6,0):(4,6,65,1), (6,1):(7,0,5,0),
 (7,0):(8,13,107,1), (7,1):(14,0,19,0),
 (8,0):(28,61,3233,6), (8,1):(25,4,84,0),
 (9,0):(42,146,6455,9), (9,1):(41,24,289,0),
 (10,0):(96,576,525264,28), (10,1):(64,91,924,0),
 (11,0):(134,1215,1200199,58), (11,1):(95,273,2976,0),
 (12,0):(257,3928,56699719,153), (12,1):(136,697,8842,0)
}
digest='eb976cd770005755c7f59e1026b3f627a4f88eefabd257a11625eedcc7936875'

def rebuild(tmp,workers):
    exe=tmp/'search'
    run([os.environ.get('CXX','c++'),'-std=c++17','-Wall','-Wextra','-O3',str(base/'search.cpp'),'-o',str(exe)],check=True)
    def part(x):
        k,h,j,m=x
        fn=tmp/('%d-%d-%d.txt'%(k,h,j))
        rec=run([str(exe),str(k),str(h),str(fn),'26',str(j),str(m)],check=True,capture_output=True,text=True)
        a,b,c,d,n,t,vis,o,r=map(int,rec.stdout.split())
        assert (a,b,c,d)==x and (n,t)==counts[k,h][:2]
        lines=fn.read_text().splitlines()
        assert len(lines)==o+r and r==0
        assert all(v.startswith('%d 1 '%k) for v in lines)
        return vis,o,lines
    tasks=[]
    for k,h in sorted(counts,reverse=True):
        m=17 if workers>1 and (k,h)==(12,0) else 1
        tasks.extend((k,h,j,m) for j in range(m))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results=dict(zip(tasks,pool.map(part,tasks)))
    maps=[]
    print('K hex seeds prefixes visits orientable nonorientable')
    for key,ref in counts.items():
        rows=[y for x,y in results.items() if x[:2]==key]
        assert (sum(y[0] for y in rows),sum(y[1] for y in rows))==ref[2:]
        for v,o,lines in rows:
            maps.extend(lines)
        print(*key,*ref,0)
    print('Visits:',sum(v[2] for v in counts.values()))
    assert audit(maps)==digest
    assert sorted(maps)==(base/'maps.txt').read_text().splitlines()
    print('Exact agreement with the saved edge records.')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    p=argparse.ArgumentParser()
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--maps-only',action='store_true')
    args=p.parse_args()
    if args.maps_only:
        assert audit((base/'maps.txt').read_text().splitlines())==digest
    else:
        with TemporaryDirectory() as tmp:
            rebuild(Path(tmp),args.jobs)
