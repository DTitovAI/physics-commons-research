"""Replay recorded file edits in memory. Does not execute recorded commands."""
from datetime import datetime
from hashlib import sha256
from pathlib import Path
import json

def digest(data):
    return sha256(data).hexdigest()

def check():
    folder = Path(__file__).resolve().parent
    versions = {}
    stamp = None
    operations = 0
    commands = {}
    rows = (folder/'actions.jsonl').read_text(encoding='utf-8').splitlines()
    for line in rows:
        item = json.loads(line)
        assert item['utc'].endswith('Z')
        time = datetime.fromisoformat(item['utc'][:-1]+'+00:00')
        assert stamp is None or stamp <= time
        stamp = time
        op, arg, out = (item[k] for k in ('operation','input','output'))
        if op == 'test':
            assert out['returncode'] == 0 and not out['stderr']
            command = arg['command']
            stem = command.split()[-1]
            assert command == 'python3 -IB '+stem and stem in versions
            commands[stem] = (versions[stem],out['stdout'])
            continue
        if op not in ('write','append','replace'):
            continue
        name = arg['path']
        assert name == Path(name).name and name not in ('.','..','')
        if op == 'write':
            assert name not in versions
            value = arg['text']
        elif op == 'append':
            value = versions[name]+arg['text']
        else:
            value = versions[name]
            for old, new in arg['changes']:
                assert value.count(old) == 1
                value = value.replace(old, new)
        data = value.encode('utf-8')
        assert out == f'{digest(data)} {len(data)} bytes'
        versions[name] = value
        operations += 1
    for name, body in versions.items():
        assert (folder/name).read_bytes() == body.encode('utf-8'), name
    for name,(body,stdout) in commands.items():
        assert body == versions[name] and versions[name[:-3]+'.txt'] == stdout
    assert len(commands) == 2
    report = json.loads(versions['lean-report.json'])
    source, = [name for name in versions if name.endswith('.lean')]
    assert report['exit_code'] == 0 and report['command'] == 'lake env lean '+source
    assert report['sha256'] == digest(versions[source].encode('utf-8'))
    assert 'sorryAx' not in report['stdout'] and not report['stderr']
    assert report['stdout'].count('depends on axioms') == versions[source].count('\ntheorem ')
    print('Technical entries',len(rows),'file edits',operations,'files matched',len(versions))
    print('Stored test and Lean source hashes match. Use the README to rerun each test.')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    check()
