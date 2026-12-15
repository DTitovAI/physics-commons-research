import numpy as np,sys,json
f=np.load('smooth%d.npz'%int(sys.argv[1]))
b=f['b']
w=list(map(int,f['w']))
p=[round(10**12*float(x)) for x in b]
p[-1]+=971*10**12-sum(p)
json.dump([w,p],open('generated-barrier.json','w'),separators=(',',':'))
