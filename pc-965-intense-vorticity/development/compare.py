"""Only read JSON and compare bytes. No recorded command is executed."""
from pathlib import Path
from hashlib import sha256
import json

here=Path(__file__).resolve().parent
folder=here.parent
entries=[json.loads(s) for s in (here/'trajectory.jsonl').read_text().splitlines()]
assert __debug__ and len(entries)==31
expected={'proof.md','Osgood.lean','README.md','check.py','check_output.txt','log.md','separation.md'}
texts={}
for event in entries:
    a=event['input']
    if not isinstance(a,dict):
        continue
    if a['action']=='write':
        for name,body in a['files'].items():
            assert name in expected and name not in texts
            texts[name]=body
    elif a['action']=='replace':
        for change in a['operations']:
            f=change['path']
            old=change['before']
            assert old in texts[f]
            texts[f]=texts[f].replace(old,change['after'],1)
assert set(texts)==expected
for name in sorted(expected):
    data=texts[name].encode()
    assert data==(folder/name).read_bytes(),name
    print(name,sha256(data).hexdigest())
test=next(e['selected_result'] for e in entries if e['input']=='python3 -I -B pc-965/check.py')
assert test.strip()==(folder/'check.txt').read_text().strip()
assert json.loads((folder/'lean-check.json').read_text())['sha256']==sha256(texts['Osgood.lean'].encode()).hexdigest()
print('Seven files, recorded test output and Lean source hash match.')
