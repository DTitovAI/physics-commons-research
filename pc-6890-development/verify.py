"""Link session excerpts to the earlier PC-6890 technical record."""
import json,hashlib,sys,subprocess,tempfile
from pathlib import Path
read=lambda p:[json.loads(x) for x in Path(p).read_text().splitlines()]
data=read('trace/events.jsonl')
calls=read('trace/codex.jsonl')
assert len(data)==27 and len(calls)==23
assert all(a['start_utc']<=a['end_utc'] and a['end_utc'].endswith('Z') for a in calls)
assert [x['start_utc'] for x in calls]==sorted(x['start_utc'] for x in calls)
sha=lambda b:hashlib.sha256(b).hexdigest()
artifacts={}
for r in data:
    if r['operation']=='local file':
        name=r['input']['name']
        s=r['input']['text']
        assert sha(s.encode())==r['output']['sha256']
        artifacts[name]=s
blocks=[r['arguments_excerpt'].split('String.raw`')[1].rsplit('`)',1)[0] for r in calls if r['purpose']=='construct proof']
assert len(blocks)==3
proof='\n'.join(blocks)+'\n'
assert proof==artifacts['proof.md']
print('Written proof reconstructed, SHA256',sha(proof.encode()))
for n,p in [('check.py','exact check and quadrature'),('Bounds.lean','auxiliary Lean source and check'),('review.md','scope and stress tests')]:
    arg=next(x['arguments_excerpt'] for x in calls if x['purpose']==p)
    body=(arg if type(arg)==str else arg[0]).split('String.raw`')[1].split('`)')[0]
    assert len(body)>300 and body in artifacts[n]
    print(n,'session excerpt matches',len(body),'characters')
assert sha(artifacts['Bounds.lean'].encode())==json.loads(artifacts['lean-report.txt'])['sha256_source']
with tempfile.TemporaryDirectory() as d:
    p=Path(d)/'check.py'
    p.write_text(artifacts['check.py'])
    result=subprocess.check_output([sys.executable,'-IB',str(p)],text=True)
    seen=next(x['output_excerpt'] for x in calls if x['purpose']=='exact check and quadrature')
    assert result.rstrip('\n')==artifacts['checks.txt'].rstrip('\n') and artifacts['checks.txt']==seen
    print('Checks agree (ignoring final blank lines on rerun)')
