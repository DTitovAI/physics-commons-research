from proofcheck3 import *
tree=load('tree')
with open('states.inc','w')as out:
 print('{',file=out)
 for p in [[]]+tree['nodes']:
    print('{'+','.join('{%d,%d}'%t for t in state(p))+'},',file=out)
 print('}',file=out)
