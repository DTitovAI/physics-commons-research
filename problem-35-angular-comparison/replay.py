"""Check technical file operations without materializing or executing the scripts."""
from datetime import datetime, timedelta
from hashlib import sha256
import json
from pathlib import Path

def check(p):
    if not p:
        raise ArithmeticError('record check failed')

root=Path(__file__).resolve().parent
rows=(root/'actions.jsonl').read_text(encoding='utf-8').splitlines()
items={}
last=None
for line in rows:
    x=json.loads(line)
    dt=datetime.fromisoformat(x['utc'].replace('Z','+00:00'))
    check(dt.utcoffset()==timedelta() and (last is None or dt>=last))
    last=dt
    op=x['operation']
    if op=='note':
        continue
    name=x['input']['path']
    path=Path(name)
    check(path.parent in (Path('angular'),Path('work')) and path.name not in ('.','..'))
    if op=='test':
        check(name in items)
        continue
    v=x['input']['contents']
    if op=='write':
        check(name not in items)
        s=v
    elif op=='append':
        s=items[name]+v
    else:
        check(op=='replace')
        s=items[name]
        for old,new in v:
            check(s.count(old)==1)
            s=s.replace(old,new)
    check(sha256(s.encode()).hexdigest()==x['output'])
    items[name]=s
wanted={Path(name).name:s for name,s in items.items() if Path(name).parent==Path('angular')}
check(set(wanted)=={'README.md','proof.md','check.py','log.md','sources.md','verification.txt','replay.py','trial.py','check_output.txt'})
for k,s in wanted.items():
    check((root/k).read_bytes()==s.encode())
check(sha256((root/'submission'/'N2.json').read_bytes()).hexdigest()=='c45b694c63f267f9e1d09838306c33dec3331dec18738c16e4e79b61d70c611c')
print('Verified',len(rows),'technical entries,',len(wanted),'reconstructed files and the polygonal input hash.')
