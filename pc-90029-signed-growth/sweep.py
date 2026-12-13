"""Run every k block at sigma=.07448. Usage: python3 sweep.py LEVEL [WORKERS].
Run in a fresh scratch directory containing the pinned 737-moments.cpp.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib, json, os, re, subprocess, sys

level=int(sys.argv[1])
if level not in (1,2):
    raise ValueError('choose 1 (standard) or 2 (refined, wider guards)')
base=Path(__file__).resolve().parent
workers=int(sys.argv[2]) if len(sys.argv)>2 else 3
sha=subprocess.check_output([sys.executable,'-IB',str(base/'build.py'),'737-moments.cpp']+(['wide'] if level==2 else []),text=True).strip()
if sha!=hashlib.sha256(Path('verify.cpp').read_bytes()).hexdigest():
    raise RuntimeError('build mismatch')
exe='./verify'+str(level)
flags=['-std=c++17','-O3','-fno-fast-math','-ffp-contract=off']
subprocess.run([os.environ.get('CXX','clang++'),*flags,'verify.cpp','-o',exe],check=True)
def one(b):
    p=subprocess.run([exe,'7448',str(level),str(b)],capture_output=True,text=True)
    lines=p.stdout.splitlines()
    if (p.returncode or p.stderr or len(lines)!=3 or
        not lines[0].startswith('sigma=7448/100000 h_level=%d '%level) or
        not lines[1].startswith('block %d passed,'%b) or
        not lines[2].startswith('VERIFIED blocks=[%d,%d) '%(b,b+1))):
        raise RuntimeError((b,p.stdout,p.stderr))
    metrics=dict(re.findall(r'(\w+)=(\S+)',lines[2]))
    counts=[int(metrics[k]) for k in ('direct','dual','rotated','polynomial','quadratic')]
    if sum(counts)!=int(metrics['leaves']) or not float(metrics['minimum'])>0:
        raise ArithmeticError(lines)
    print(lines[-1],flush=True)
    return dict(block=b,lines=lines,leaves=sum(counts),quadratic=counts[-1])
with ThreadPoolExecutor(workers) as pool:
    results=sorted(pool.map(one,[10,9,11,8,12,7,6,5,4,3,2,1]),key=lambda r:r['block'])
if [r['block'] for r in results]!=list(range(1,13)):
    raise RuntimeError('block list')
totals={k:sum(r[k] for r in results) for k in ('leaves','quadratic')}
print(level,sha,totals,flush=True)
Path('level%d.json'%level).write_text(json.dumps(dict(level=level,flags=flags,sha256=sha,totals=totals,results=results),indent=2)+'\n')
