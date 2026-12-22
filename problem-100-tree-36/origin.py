"""Check how the eight extra rays arise from the initial five."""
from check import *
from itertools import chain
cs=json.loads(Path(__file__).with_name('cone.json').read_text())['orbits']
g=group()
r=(-13,11,11,11,11,11,11,11,11)
seed=[(1,1,1,0,0,0,0,0,0),r,(-66,33,33)+(100,)*6,(-27,-27,54)+(100,)*6,fuse(r,r)]
require(all(tuple(a) in orbit(b,g) for a,b in zip(cs,seed)),'seed')
eq={y:k for k,z in enumerate(cs) for y in orbit(z,g)}
seen=set()
for i,j in combinations_with_replacement(range(5),2):
    for x in orbit(seed[i],g):
        for y in orbit(seed[j],g):
            k=eq.get(fuse(x,y))
            if k is not None and k>=5:seen.add((k,i,j))
require({i for i,j,k in seen}==set(range(5,13)),'escape list')
print('Extra orbit, parents (zero based):',sorted(seen))
