import numpy as np,json
from pathlib import Path as P
modes=np.array([(p,q) for p in range(5) for q in range(-4,5) if p or q>0])
k2=(modes**2).sum(axis=1)
def start():
 data=json.loads(P('work/upstream/source/record/record_submission.json').read_text())
 s=np.array([[f['cos'],f['sin']] for f in data['slabs']])
 d=s[:,:,4+modes[:,0],4+modes[:,1]]
 return d*k2/np.sqrt(2)
if __name__=='__main__':
 x=start()
 print(np.linalg.norm(x,axis=(1,2)).min(),np.linalg.norm(x,axis=(1,2)).max())
 a=(x**2).mean(axis=0).sum(0)
 for j in np.argsort(-a)[:12]:
    print(tuple(modes[j].tolist()),'%7.4f'%a[j],np.round(x[::20,:,j],3).ravel())
 print('temporal jump',np.round(np.linalg.norm(np.diff(x,axis=0),axis=(1,2))[::5],3))
 print('max slab xyz speed bound each 10',np.round((np.linalg.norm(x,axis=1)*np.sqrt(2/k2)).sum(1)[::10],2))
 print('energy by cos/sin and parity')
 for v in [0,1]:
    for p in [0,1]:
        for q in [0,1]:
            print(v,p,q,round(np.linalg.norm(x[:,v,(modes[:,0]%2==p)&(modes[:,1]%2==q)]),4))
