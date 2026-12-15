"""Rebuild normalized research files in memory. No command from the record is run."""
import json
from datetime import datetime
from hashlib import sha256
from pathlib import Path
if not __debug__:raise SystemExit("Enable assertions")
d=Path(__file__).resolve().parent
versions={}
last=None
edits=0
rows=(d/'actions.jsonl').read_text().splitlines()
for row in rows:
    e=json.loads(row)
    tm=datetime.fromisoformat(e['utc'].replace('Z','+00:00'))
    assert tm.utcoffset().total_seconds()==0 and (not last or last<=tm)
    last=tm
    op=e['operation']
    if op=="dual factors":
        hashes=e['output']['sha256']
        assert set(hashes)=={f'factors{i}.json' for i in range(1,7)}
        for filename,value in hashes.items():assert sha256((d/filename).read_bytes()).hexdigest()==value
        print("Verified six integer factor files by SHA256")
    if op not in ('write','replace','append'):continue
    a=e['input']
    file=a['path']
    assert file==Path(file).name
    if op=='write':
        assert file not in versions
        text=a['text']
    elif op=='append':
        text=versions[file]+a['text']
    else:
        text=versions[file]
        for before,after in a['changes']:
            assert text.count(before)==1
            text=text.replace(before,after)
    raw=text.encode()
    assert e['output']==sha256(raw).hexdigest()+' '+str(len(raw))+' bytes'
    versions[file]=text
    edits+=1
for f,t in versions.items():
    assert (d/f).read_bytes()==t.encode(),f
report=json.loads(versions['lean-report.json'])
lean=next(t for f,t in versions.items() if f.endswith('.lean'))
assert sha256(lean.encode()).hexdigest()==report['sha256']
assert report['exit_code']==0 and not report['stderr'] and 'sorry' not in report['stdout']
print(len(rows),"entries,",edits,"edits,",len(versions),"file names reconstructed, including intermediate versions",sorted(versions))
