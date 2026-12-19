from smooth_search import *
import smooth
# Conservative margins for the continuous-geometry upper and lower bounds.
def polish(z,name):
    smooth.LIMITS[:]=[24.0935,5.301,5.204,.09516]
    for p,t,n,fr,w0 in [(.00022,40,176,22,8e-8),(.002,30,212,24,8e-8),(.03,18,256,26,2e-7)]:
        z=solve(z,name,16,fr,2*fr,176,n,0.,t,w0,p,1.e-11,1.e-19,50)
    f=field(z,34,68,192,False)
    print('final',name,'J',float(f@f),flush=True)
if __name__=='__main__':
    polish(load(sys.argv[1]),sys.argv[2])
