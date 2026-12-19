"""Check the two technical records as inert data, without replay."""
from datetime import datetime
from pathlib import Path
from hashlib import sha256
import json
assert __debug__
base = Path(__file__).resolve().parent


def digest(name):
    return sha256((base/name).read_bytes()).hexdigest()


def rows(name):
    return [json.loads(s) for s in (base/name).read_text().splitlines()]


def moment(row):
    s = row['utc']
    assert s.endswith('Z')
    return datetime.fromisoformat(s[:-1]+'+00:00')


meta = json.loads((base/'record.json').read_text())
for file, expected in meta['recorded_files'].items():
    assert Path(file).name == file and digest(file) == expected
assert digest('actions.jsonl') == meta['actions_sha256']
actions = rows('actions.jsonl')
log = rows('run.jsonl')
assert log[0]['event'] == 'input' and log[0]['sha256'] == digest('input.md')
assert len(log)-1 == len(actions) == 2*meta['paired_operations']
assert actions[0]['utc'] == meta['first_action']
assert actions[-1]['utc'] == meta['last_result']
assert log[2]['stdout'] == (base/'input.md').read_text()
redactions = 0
for i in range(meta['paired_operations']):
    a, b = actions[2*i:2*i+2]
    c, d = log[2*i+1:2*i+3]
    assert a['index'] == b['index'] == i+1
    assert a['kind'] == 'custom_tool_call' and b['kind'] == 'custom_tool_call_output'
    assert c['event'] == 'request' and d['event'] == 'result'
    assert moment(a) <= moment(c) <= moment(d) <= moment(b)
    assert c['command'].rstrip('\n') in a['input']
    out = ''.join(x['text'] for x in b['output'])
    assert d['stdout'] in out and d['stderr'] in out
    redactions += sum(r['occurrences'] for e in (a, b) for r in e.get('redactions', []))
assert redactions == meta['removed_path_occurrences']
assert (base/'outcome.md').read_text() in log[-2]['command']
print('Verified', len(actions)//2, 'paired operations and', len(meta['recorded_files']), 'run files.')
