"""Recreate the entire numerical part of the submission, with no external inputs."""
import json
import sys
from pathlib import Path
from stars import weights
from uniform import build

def a(c=0,h=0,i=0,N=0):
 return {k:v for k,v in locals().items() if v} or {'c':0}
def line(*args,bound=None):
 return {'region':[{'start':s,'count':m} for s,m in args],**({'sum':[['i',a(1),bound]]} if bound else {})}
def specification():
 L=[line((a(i=1),a(h=1)),bound=a(-1,h=1)),
    line((a(-1,h=1,i=1),a(h=1,i=-1)),(a(),a(i=1)),bound=a(-2,h=1)),
    line((a(),a(h=1)),(a(-2),a(1))),line((a(),a(h=1)),(a(-1),a(1))),line((a(),a(-1,h=1)),(a(-2),a(2)))]
 R=[line((a(i=1),a(-1,h=1)),bound=a(h=1)),
    line((a(h=1,i=1),a(-1,h=1,i=-1)),(a(),a(i=1)),bound=a(-2,h=1)),
    line((a(),a(-1,N=1))),line((a(),a(-1,h=1)),(a(-1),a(1))),line((a(),a(h=1)),(a(-2),a(2)))]
 return {'lhs':L,'rhs':R,'instances':[{'N':n,'map_file':f'case{n}.map','witness_file':f'case{n}.json'} for n in range(6,15,2)]}


def main(out):
    assert __debug__
    out.mkdir(exist_ok=True,parents=True)
    spec = specification()
    (out/'family.json').write_text(json.dumps(spec,indent=1)+'\n')
    for inst in spec['instances']:
        n = inst['N']
        left,right,f = build(n)
        size = 1 if len(right) <= 8 else 2
        (out/inst['map_file']).write_bytes(b''.join(v.to_bytes(size,'little') for v in f))
        stars = weights(n, left, right)
        assert len(stars) == (1<<n)-2
        obj = {'witnesses':[{'star':s} for s in stars]}
        (out/inst['witness_file']).write_text(json.dumps(obj,separators=(',',':'))+'\n')
        print(n,len(f),len(stars))


if __name__ == '__main__':
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'rebuilt'))
