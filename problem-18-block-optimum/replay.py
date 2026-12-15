"""Check the recorded edits and saved outputs without executing embedded commands."""
from datetime import datetime
from pathlib import Path
from hashlib import sha256
import json
if not __debug__:
    raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
texts={}
last=None
history=(here/'trace.jsonl').read_text().splitlines()
runs=0
for row in map(json.loads,history):
    dt=datetime.fromisoformat(row['utc'].replace('Z','+00:00'))
    assert dt.utcoffset().total_seconds()==0 and (last is None or last<=dt)
    last=dt
    op,inpt,out=row['operation'],row['input'],row['output']
    if op=='official local check':
        assert inpt['file']=='submission/certificate.json'
        assert sha256((here/inpt['file']).read_bytes()).hexdigest()==inpt['sha256']
        assert out==json.loads((here/'check.json').read_bytes())
        runs+=1
    if op not in ('write','replace','append'):continue
    name=inpt['path']
    assert Path(name).name==name
    if op=='write':
        assert name not in texts
        s=inpt['text']
    elif op=='replace':
        s=texts[name]
        for before,after in inpt['changes']:
            assert s.count(before)==1
            s=s.replace(before,after)
    else:
        s=texts[name]+inpt['text']
    data=s.encode()
    assert out==sha256(data).hexdigest()+' '+str(len(data))+' bytes'
    texts[name]=s
for name,s in texts.items():
    assert (here/name).read_bytes()==s.encode(),name
assert runs>=2
assert json.loads((here/'check_output.txt').read_bytes())==json.loads((here/'check.json').read_bytes())
print(len(history),'records,',len(texts),'files reconstructed,',runs,'original checker reports matched')
