from grow import *
import json
group={}
for j,(_,raw,*_) in enumerate(json.load(open('work/win.json')),1):
 for h,c in candidates(7,dict(raw),True):
    l,r=face(c)
    if len(set(labels(8,l)))<9:continue
    group.setdefault(signature(8,c),(j,h,len(l),list(c.items())))
print(len(group), Counter(x[2] for x in group.values()))
json.dump(sorted(group.values(),key=lambda x:x[2]), open('work/trial.json','w'))
