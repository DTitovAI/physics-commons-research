"""Recheck how the fit records enter the submitted files. No transcript is executed.
Optional argument: path to the author's earlier #620 submission/proof.json.
"""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit('Assertions must be enabled')
here=Path(__file__).resolve().parent
data=here/'fit'
root=here.parent
def read(p):
    return json.loads(p.read_text())
def encode(d):
    return (json.dumps(d,indent=2)+'\n').encode()

axis=read(root/'axial-kernel.json')
low=read(data/'polynomial-low3.json')
low['eta']='0'
for i,block in enumerate(low['grams']):
    for j,row in enumerate(block):
        for k,v in enumerate(row):
            row[k]=str((99*Q(v)+Q(axis['grams'][i][j][k]))/100)
low['cosine_coefficients']=['0.9125941802605966','0.2523628268208284']
assert encode(low)==(root/'tilted-kernel.json').read_bytes()
print('Tilted kernel reproduced byte for byte from the two fitted matrices.')

target=(root/'submission'/'proof.json').read_bytes()
assert sha256(target).hexdigest()=='eba0de985a2ef447146a0c285d2fd6bc364acbab8ad5d966d98f4c5851c575b8'
ten=json.loads(target)['proofs'][1]
parts=[]
for name,goal in [('mid55','32.7170'),('edge8f','32.71697'),('m95b','32.71697'),('cap8','32.71588')]:
    record=read(data/(name+'.json'))
    assert record['n']==10
    part=record['piece']
    part['name']=name
    part['g']=str(Q(goal)/45)
    parts.append(part)
assert parts==ten['pieces'][4:]
print('Four fitted pieces match, in order.')
if len(sys.argv)==2:
    old=Path(sys.argv[1]).read_bytes()
    assert sha256(old).hexdigest()=='e6780b27d7eed3a84bbb3884f88219a4ff8840b2908fe7975baf6bb45b380bb5'
    nine,base=json.loads(old)['proofs']
    prev=[base['pieces'][j] for j in (0,1,6,4)]
    result={'proofs':[nine,{'N':10,'candidate':base['candidate'],'pieces':prev+parts}]}
    assert encode(result)==target
    print('All of submission/proof.json reconstructed byte for byte using #620.')
else:
    print('Pass the #620 file as an argument to check the inherited pieces too.')
