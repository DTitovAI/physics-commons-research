from pathlib import Path
import numpy as np,sys
D=int(sys.argv[1])
Q=2**18
p=Path(sys.argv[2])
with np.load('scratch/final1-%d.npz'%D) as f:
 out={'order':f['order']}
 amp=[]
 for i in range(144):
  A=np.rint(Q*f['A%d'%i]).astype(np.int64)
  U=A.reshape(len(A),-1)
  amp.append(abs(U@U.T).sum(1).max()/Q**2)
  out['A%d'%i]=A/Q
np.savez_compressed(p,**out)
print('D',D,'bytes',p.stat().st_size,'amax',max(amp),'product',np.prod(amp))
