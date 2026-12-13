"""Extract a short digest from the two proposer-verifier runs. Python 3.9+."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
import json, sys
d=Path(sys.argv[1])
def require(ok):
    if not ok: raise ValueError('certificate inconsistency')
def check(path,h):
    require(sha256(path.read_bytes()).hexdigest()==h)
check(d/'refs/validated_tg.py','e66b72112e03346d80d9b9a052fb8fea1d5228e97663159347326d6f595cb15a')
out={}
for name,path,digest in [
    ('base','refs/optimized_control_certificate.json','bde3e37587e708023c20169894c5fe6a751c83f783301102f960120a77a6611e'),
    ('zhang','737-lower_input.json','d1064f5b8e6ca04a7adf0a5b108fc9526a7cc5c52a8c8529c0a11a216bf37139')]:
    check(d/path,digest)
    a=json.loads((d/path).read_bytes())
    result=json.loads((d/(name+'.json')).read_bytes())
    require(all(result[k] is True for k in ['certified','krawczyk_interior','contraction','lower_bound_verified']))
    require(result['admissibility']['envelope_certified'] is True)
    bound=F(a['claimed_lower_bound'])
    require(bound==F(result['claimed_lower_bound']))
    edge=F(a['k'])*(F(a['c_center'][1])-F(a['c_radius']))
    require(edge>bound)
    out[name]={k:result[k] for k in ['certified','admissibility','root_box','krawczyk_interior','contraction','growth_lower_endpoint','claimed_lower_bound','lower_bound_verified','lower_bound_margin']}
    out[name].update(input_sha256=digest,exact_lower_edge=str(edge))
L0=F(out['base']['claimed_lower_bound'])
L=F(out['zhang']['claimed_lower_bound'])
U=F(7448,100000)
require(L0==F('0.07349546544') and L==F('0.07363524486874') and L0<L<U)
require(U-L==F('0.00084475513126') and U-L0==F('0.00098453456')<F('0.001'))
require((F('0.21433')+U-L+L0)**2<F(1,12))
print(json.dumps(out,indent=2))
