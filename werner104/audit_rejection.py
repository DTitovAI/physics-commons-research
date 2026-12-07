"""Adversarial controls for the two exact verifiers. Run with python3 -I."""
from pathlib import Path
import json, tempfile, gzip, importlib.util
def load(name):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(name+'.py'))
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
V=load('verify_cover')
C=load('criterion')
def refuse(why,func,*a):
    try:func(*a)
    except (ArithmeticError,ValueError) as e:
        print('REJECT as expected:',why,'-',str(e).split(',')[0][:46]);return
    raise RuntimeError('bad input accepted: '+why)
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/'bad.gz'
    def test(name,doc):
        p.write_bytes(gzip.compress(json.dumps(doc).encode()))
        refuse(name,V.main,p,490)
    test('missing a whole half of the domain',dict(tree=[2,-1,-1],failed=[],witness=[]))
    test('one constant answer',dict(tree=0,failed=[],witness=[[2,[0]*8,[]]]))
    test('wrong probability mass',dict(tree=0,failed=[],witness=[[2,[0]*8,[[0,1,0,0,1]]]]))
    test('illegal subdivision',dict(tree=[9,-1,-1],failed=[],witness=[]))
refuse('binary projective axis',C.check,[['1/2',1,0,0,1],['1/2',-1,0,0,1]])
refuse('negative effect',C.check,[['1/2',2,0,0,1],['1/2',-2,0,0,1]])
refuse('incomplete measurement',C.check,[['1/2','1/2',0,0,1]])
print('PASS seven negative controls')
