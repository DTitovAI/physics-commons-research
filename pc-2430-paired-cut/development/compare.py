"""Reconstruct six files and a test transcript. Never execute the recorded input."""
import hashlib
import json
import re
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions for this comparison.")

here = Path(__file__).resolve().parent
records = list(map(json.loads, (here / 'trajectory.jsonl').read_text().splitlines()))
by_step = {r['step']: r for r in records}
assert len(records) == len(by_step) == 40
assert all(r['event'] == 'tool_call' for r in records)
assert all(a['utc'] <= b['utc'] for a, b in zip(records, records[1:]))
tick = chr(96)

def initial(step, name):
    cmd = by_step[step]['input']
    assert 'pc-2430/' + name in cmd.split(tick, 1)[0]
    body = cmd.split(tick, 1)[1].split(tick + ')', 1)[0]
    # The README writer switches to ordinary strings to insert inline-code delimiters.
    body = body.replace(tick + '+"' + tick, tick).replace(tick + '"+String.raw' + tick, tick)
    return body + '\n'

def edit(text, step, name, count):
    cmd = by_step[step]['input']
    assert "('pc-2430/" + name + "',[[" in cmd
    fragment = cmd.split("',[[", 1)[1].rsplit(']])', 1)[0]
    tokens = re.findall(r"String[.]raw`([^`]*)`|'([^']*)'", fragment)
    assert len(tokens) == 2 * count
    words = [raw or quoted.replace('\\\\', '\\') for raw, quoted in tokens]
    for old, new in zip(words[::2], words[1::2]):
        assert old and text.count(old) == 1
        text = text.replace(old, new)
    return text

def check(name, text):
    expected = (here.parent / name).read_bytes()
    assert text.encode() == expected, name
    print(name, len(expected), hashlib.sha256(expected).hexdigest())

check('proof.md', edit(initial(42, 'proof.md'), 108, 'proof.md', 3))
check('graph.md', edit(initial(44, 'graph.md'), 115, 'graph.md', 1))
check('Pairs.lean', initial(64, 'Pairs.lean'))
check('check.py', initial(67, 'check.py'))
check('README.md', initial(109, 'README.md'))
check('log.md', initial(110, 'log.md'))
check('check.txt', by_step[68]['selected_result'] + '\n')
assert 'AssertionError' in by_step[113]['selected_result']
assert by_step[65]['selected_result'] == by_step[111]['selected_result'] == 'pc-2430 Pairs.lean 0'
print('Six reconstructed files and one saved calculation transcript agree exactly.')
