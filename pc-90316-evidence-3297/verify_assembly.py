"""Compare the supplied technical evidence with an existing copy of the pinned trace."""
import hashlib
import json
import sys
from pathlib import Path
here=Path(__file__).resolve().parent
def sha(data):
    return hashlib.sha256(data).hexdigest()
def require(condition,what):
    if not condition:
        raise ValueError(what)
spec=json.loads((here/'assembly.json').read_bytes())
for line in (here/'SHA256SUMS').read_text().splitlines():
    digest,filename=line.split('  ',1)
    require(Path(filename).name==filename and sha((here/filename).read_bytes())==digest,filename)
trace=Path(sys.argv[1]).read_bytes()
require(sha(trace)==spec['trace_sha256'],'trace.jsonl has a different digest')
rows=[json.loads(line) for line in trace.splitlines()]
parts={}
for line in (here/'events.jsonl').read_text().splitlines():
    r=json.loads(line)
    if 'input_file' in r:
        name=r['input_file']
        require(Path(name).name==name,'filename')
        data=(here/name).read_bytes()
        require(sha(data)==r['sha256'],name)
        if r['wrapper_status']=='completed':
            parts[name]=data
buf=(b'\n'*spec['separator_lfs']).join(parts[x] for x in spec['parts'])
n=spec['remove_leading_lfs']
require(buf.startswith(b'\n'*n),'initial line break')
buf=buf[n:]
row=rows[spec['trace_line']-1]
require(row['input']['name']=='proof.md' and row['input']['text'].encode('utf-8')==buf,'proof mismatch')
require(sha(buf)==spec['assembled_sha256'],'assembled file')
print('Exact match with the proof text in trace line',spec['trace_line'],sha(buf))
