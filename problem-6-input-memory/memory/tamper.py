"""Small negative tests of exact certificate and Pauli-map checks."""
from proofcheck3 import *
from copy import deepcopy
def reject(fun,*args):
    try:fun(*args)
    except AssertionError:return
    raise ValueError("intentionally modified input passed")
v=load('tree')
b=Matrix()
i=next(i for i,c in enumerate(v['covers'])if c is not None)
u=state(v['paths'][i]);good=v['covers'][i]
check(u,b,good)
w=deepcopy(good);w[1][1]+=1;reject(check,u,b,w)
w=deepcopy(good);w[0]=[0,0];reject(check,u,b,w)
j,m=v['edges'][0];x=advance(state(v['nodes'][0]),1,1);y=state(v['paths'][j])
verify_map(x,y,m)
w=m.copy();w[3]*=-1;reject(verify_map,x,y,w)
w=m.copy();w[3]=w[4];reject(verify_map,x,y,w)
print("rejected four altered certificates/maps")
