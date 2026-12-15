"""Control cases for the certificate. An endpoint grid alone can miss phase errors."""
from sensitivity import *
nodes=json.loads(Path(__file__).with_name('dual.json').read_text())
setup('14.315','1e-8')
scores=[v.evaluate(z) for z in nodes]
assert all(s[1]>0 for s in scores)
coarse=min(v.bridge(a,b).lower() for a,b in zip(scores,scores[2:]))
print('worst two-interval merge',coarse.str(10));assert coarse<0
# With the same normalized response tested at the longer allowed time,
# the certified explicit pulse is feasible, so exclusion must fail.
setup('14.319','1e-8')
m=check(nodes)
print('invalid time extension',m.str(10));assert m<0
setup('13.5','0.13')
case=next(row for row in json.loads(Path(__file__).with_name('frontier.json').read_text()) if row[0]=='13.5' and row[1]=='0.13')
assert check(case[-1])>0
setup('13.5','0.2')
w=check(case[-1])
print('unsupported sensitivity extension',w.str(10));assert w<0
print('PASS. All three unsupported extensions were detected.')
