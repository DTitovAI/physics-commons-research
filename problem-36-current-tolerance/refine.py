from shape_search import *
def improve(z,name):
    for j,(p,t,n) in enumerate([(1.e-6,100,96),(3.e-6,120,128),(2e-5,100,144),
                                 (.00012,50,176),(.001,50,256),(.02,18,352)]):
        z=solve(z,name+str(j)+'.json',16,22 if j<4 else 28,40 if j<4 else 54,128 if j<4 else 160,n,0.,t,4e-8,p,1e-10,5e-19,20)
    save(z,name+'final.json')
if __name__=='__main__': improve(load(sys.argv[1]),sys.argv[2])

