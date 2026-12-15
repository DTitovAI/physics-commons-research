"""Confirm the lower resource layers of the signed generator tables."""
from step import *
tree=json.loads(Path('tree.json').read_text())
assert tree['nodes']==nodes[1:]
for i in (1,2):
 links=[]
 for j,frame in tree['edges'][126*(i-1):126*i]:
  if tree['covers'][j] is None:
   k=nodes.index(tree['paths'][j])
   assert k in (3,4)
   links.append(k)
 print('old orbit',i,'five-to-three non-product indices',sorted(links))
 assert links.count(3)==int(i==1) and links.count(4)==12*int(i==1)
# Explicit functional gap for the six-input state E.
W=[list(map(int,row.split())) for row in Path('witness.txt').read_text().splitlines()]
assert len(W)==5 and all(len(w)==64 and w[0]==0 and max(map(abs,w))<=10**6 for w in W)
E6=states[5]
r=scl(-1000100,E6[0])
for x,y in zip(W[4],E6):r=add(r,scl(x,y))
assert E6[0]==(364,4) and r==(-251246592,95015496)
assert sign(sub(r,scl(375,E6[0])))>0
print('E exceeds the common cut by more than 375 units')

ss=sum(k*k for k in W[4])
assert ss==8130644796025 and (375*30500)**2>16*ss
print('strict trace-distance gap > 1/30500')
