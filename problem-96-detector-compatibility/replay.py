"""Reconstruct recorded text files in memory. Never execute code found in a record."""
import json
from datetime import datetime
from hashlib import sha256
from pathlib import Path

if not __debug__: raise RuntimeError("Enable assertions")
root=Path(__file__).resolve().parent
history=(root/'actions.jsonl').read_text().splitlines()
versions={}
last=None
for entry in map(json.loads,history):
    when=datetime.fromisoformat(entry['utc'].replace('Z','+00:00'))
    assert when.utcoffset().total_seconds()==0 and (last is None or when>=last)
    last=when
    op=entry['operation']
    arg=entry['input']
    if op=='draft' and arg['name']=='star.json':
        assert sha256(arg['contents'].encode()).hexdigest()==entry['output']
        versions['submission/star.json']=arg['contents']
    if op=='local numerical exploration' and arg==['problem-37/verify.py']:
        assert entry['output']['returncode']==0
        versions['enclosure.txt']=entry['output']['output']
    if op not in ('write','append','replace'): continue
    name=arg['path']
    assert Path(name).name==name
    if op=='write':
        assert name not in versions
        s=arg['text']
    elif op=='append':
        s=versions[name]+arg['text']
    else:
        s=versions[name]
        for old,new in arg['changes']:
            assert s.count(old)==1
            s=s.replace(old,new)
    raw=s.encode()
    assert entry['output']==sha256(raw).hexdigest()+' '+str(len(raw))+' bytes'
    versions[name]=s
for name,s in versions.items():
    assert (root/name).read_bytes()==s.encode(), name
print(len(history),'UTC entries,',len(versions),'files reproduced in memory.')
if 'build.py' in versions: print('Use build.py separately for submission/circuit.json.')
