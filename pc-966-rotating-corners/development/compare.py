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

check('three.md',initial(173,'three.md'))
lean=initial(144,'Bounds.lean').replace('import Mathlib',calls[147].split(tick)[1],1)
check('Bounds.lean',edits(lean,149))

arr=calls[169].split('\n')[0].split(',',1)[1].rstrip(')')
assert len(json.loads(arr))==38
arr=arr.replace('1333,','1333,\n           ').replace('1407,','1407,\n           ')
def with_cuts(name,text,old):
    addition=calls[169].split("pc-966/"+name,1)[1].split(tick)[1].replace('$'+'{arr}',arr)
    assert text.count(old)==1
    return text.replace(old,addition)
direct=edits(initial(151,'replay.py'),152)
direct=with_cuts('replay.py',direct,'    h=A(28)/10')
a,b=json.loads(calls[172].splitlines()[1].split('concat(')[1].split(']]')[0]+']]')[0]
check('replay.py',direct.replace(a,b,1))

basic=initial(92,'bounds.py').rstrip()+'\n\n'+initial(101,'bounds.py')
basic=basic.replace("g=Cells(4,str(arb(x).unique_fmpz()),L,360) if False else Cells","g=Cells")
basic=with_cuts('bounds.py',basic,'    for m in range(4,12):')
basic=edits(basic,172)
start=basic.index('    def sweep(')
end=basic.index('def speed(')
# Step 177 removes the method while retaining its trailing blank line.
check('bounds.py',basic[:start]+'\n'+basic[end:])
