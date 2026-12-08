from start import *
import ctypes as C,time,sys
lib=C.CDLL(str(P('work/flowb.dylib').resolve()))
ptr=C.c_void_p
lib.init.argtypes=[C.c_int]*4
lib.init.restype=ptr
lib.evaluate.argtypes=[ptr]*3
lib.evaluate.restype=C.c_double
lib.release.argtypes=[ptr]
class Flow:
 def __init__(self,lg=7,K=60,steps=4,order=8):
    self.obj=lib.init(lg,K,steps,order)
 def __del__(self):lib.release(self.obj)
 def fg(self,x,g=True):
    z=np.ascontiguousarray(x.reshape(100,80),float)
    n=np.linalg.norm(z,axis=1,keepdims=True)
    z=z/n
    a=np.zeros_like(z)
    J=lib.evaluate(self.obj,z.ctypes.data,a.ctypes.data if g else None)
    if not g:return J
    return J,((a-z*(a*z).sum(1,keepdims=True))/n).ravel()
def save_json(path,x):
 z=x.reshape(100,2,40)
 z=z/np.linalg.norm(z,axis=(1,2),keepdims=True)
 slabs=[]
 w=np.zeros((100,2,9,9))
 w[:,:,4+modes[:,0],4+modes[:,1]]=z*np.sqrt(2)/k2
 for slab in w:
    slabs.append({'cos':slab[0].tolist(),'sin':slab[1].tolist()})
 P(path).write_text(json.dumps(dict(slabs=slabs),separators=(',',':'))+'\n')
if __name__=='__main__':
 x=start().ravel()
 rng=np.random.default_rng(112)
 if len(sys.argv)>1:x=np.load(sys.argv[1]).ravel()
 for opt in [(7,61,4,8),(7,61,2,12),(7,61,2,10),(7,61,2,9),(7,61,4,6)]:
    f=Flow(*opt)
    ts=time.time();J,g=f.fg(x)
    if opt[2:]==(4,8):g0=g
    print(opt,np.sqrt(J),np.linalg.norm(g)/J,'diff',np.linalg.norm(g-g0)/J,'time',time.time()-ts,flush=True)
