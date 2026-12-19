from smooth_search import *
def fit(z,name):
    for p,t,n,fr,w0 in [
          (6e-7,55,96,19,1e-7),(2e-6,110,112,20,3e-8),
          (7.e-6,60,128,21,5e-8),(6e-5,50,144,22,8e-8),
          (.0007,25,176,24,1e-7),(.02,12,256,26,2e-7)]:
        z=solve(z,name,16,fr,2*fr,128 if fr<24 else 160,n,0.,t,w0,p,2.e-11,1.e-19,50)
    f=field(z,34,68,180,False)
    print('final',name,'J',float(f@f),flush=True)
if __name__=='__main__':
    for file in sys.argv[1:]:
        fit(load(file),file[:-5]+'-fit.json')

