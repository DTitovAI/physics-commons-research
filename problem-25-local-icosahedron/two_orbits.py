from search import *
from scipy.optimize import differential_evolution
A=next(flags())
p=(np.sqrt(5)-1)/4
D=unit(np.linalg.inv(A).T)
def sig(x):
    v,e,f=A@x
    return np.array([p+(1-p)*v*v,e,(3*f*f-1)/2])
def coord(a,b):
    return unit(A.T@np.array([a,(1-a)*b,(1-a)*(1-b)]))
def fun(y,parity=False):
    x=coord(*y[:2]);z=coord(*y[2:])
    pairs=x@z-2*(D@x)*(D@z) if parity else [x@z]
    return np.r_[sig(x),sig(z),pairs]
if __name__=='__main__':
    for parity in [False,True]:
        res=differential_evolution(lambda x:max(fun(x,parity)),[(0,1)]*4,seed=753,tol=1e-10)
        print(parity,res.fun,res.x,fun(res.x,parity),flush=True)
