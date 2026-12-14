"""Reconstruct the selected file history in memory. Execute no recorded commands."""
from datetime import datetime
from hashlib import sha256
from pathlib import Path
import json
if not __debug__:
    raise RuntimeError('Enable assertions')
here=Path(__file__).resolve().parent
versions={}
events=(here/'actions.jsonl').read_text().splitlines()
prev=None
count=0
for line in events:
    x=json.loads(line)
    ts=datetime.fromisoformat(x['utc'].replace('Z','+00:00'))
    assert ts.utcoffset().total_seconds()==0 and (prev is None or prev<=ts)
    prev=ts
    f=x['input']
    op=x['operation']
    if op=='prototype':
        assert sha256(f['source'].encode()).hexdigest()==x['output']
    if op not in ('write','replace','append'):
        continue
    name=Path(f['path']).name
    assert f['path']=='pc-2735/'+name and name!='actions.jsonl'
    if op=='write':
        assert name not in versions
        data=f['text']
    elif op=='append':
        data=versions[name]+f['text']
    else:
        data=versions[name]
        for a,b in f['changes']:
            assert data.count(a)==1
            data=data.replace(a,b)
    raw=data.encode()
    assert x['output']==sha256(raw).hexdigest()+' '+str(len(raw))+' bytes'
    versions[name]=data
    count+=1
for f,t in versions.items():
    assert (here/f).read_bytes()==t.encode(),f
print('UTC records',len(events),'edits',count,'exact files',len(versions))
print(*sorted(versions))
