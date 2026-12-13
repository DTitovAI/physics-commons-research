"""Cross-check selected original file writes and edits using only text operations.
No command from the session record is executed. Python 3 standard library.
"""
import difflib
import json
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled")
here=Path(__file__).resolve().parent
calls={int(row['step']):row['input'] for row in
       map(json.loads,(here/'trajectory.jsonl').read_text().splitlines())}
tick=chr(96)

def initial(i,name):
    return calls[i].split('pc-966/'+name,1)[1].split(tick)[1].strip()+'\n'

def edits(s,i):
    line=next(x for x in calls[i].splitlines() if '[["' in x)
    for a,b in json.loads(line[line.index('[['):line.rindex(']]')+2]):
        s=s.replace(a,b,1)
    return s

def check(name,s):
    actual=(here.parent/name).read_bytes()
    if s.encode()!=actual:
        print('\n'.join(list(difflib.unified_diff(s.splitlines(),actual.decode().splitlines(),n=1))[:20]))
        raise ValueError(name)
    print(name,len(actual),'bytes, exact match')

check('Extrema.lean',initial(65,'Extrema.lean'))
check('tangent.py',edits(initial(35,'tangent.py'),51))
check('cross_tangent.py',edits(initial(53,'cross_tangent.py'),55))
check('threefold.md',edits(initial(83,'threefold.md'),111))
check('integrals.md',initial(86,'integrals.md'))

# Optional additional comparisons with the earlier #660 source directory.
if len(sys.argv)!=2:
    print('Pass the #660 materials directory to check the inherited code too.')
    raise SystemExit()
old=Path(sys.argv[1])
code=(old/'replay.py').read_text()
head,_,tail=calls[45].split('pc-966/cross_speed.py',1)[1].split(tick)[1:4]
direct=code[code.index("from flint"):code.index("if __name__")]
direct=direct.replace("print('m',m,'L',l,'number of cuts',len(points),'worst signed excess excluding strict-prefix test in 1/100000',worst)","return worst")
check('cross_speed.py',(head+direct+tail).strip()+'\n')

base=(old/'bounds.py').read_text()
cuts=json.loads((here/'cuts.json').read_text())
assert len(cuts)==36 and sum(len(xs[-1]) for xs in cuts)==731
head,_,tail=calls[31].split('pc-966/speed.py',1)[1].split(tick)[1:4]
tail=tail.replace(next(l for l in tail.splitlines() if 'cuts.map' in l),'\n'.join(
    '    '+json.dumps(c,separators=(',',':'))+',' for c in cuts))
common=base.split('"""',2)[2].split('def verify()')[0].lstrip()
common=common.replace('assert 4*best < m*R','assert (best < R if m==3 else 4*best < m*R)')
earlier=base[base.index('def verify()'):base.index('if __name__')].replace('def verify():','def earlier_bounds():')
tail=tail.replace("    speed(3,'2.6')","    earlier_bounds()\n    speed(3,'2.6')")
check('speed.py',(head+common+earlier+tail).strip()+'\n')
