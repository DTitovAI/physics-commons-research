from shape_search import *
def seed(i):
    rad,major,swing,tilt,alpha,spread=[(.69,1,0,0,0,0),(.53,1,0,0,0,0),(.8,1.13,0.,0,0,0),(.65,1,.12,0,0,.3),
        (.65,1.04,.125,.3,0.,.15),(.59,1.08,.05,-.4,.18,.17),(.68,1.02,.1,.05,-.2,.24),(.54,1.02,.09,.45,.25,0),
        (.65,1.,.15,-.12,-.2,-.05),(.68,1.08,.13,.62,.12,.18),
        (.58,1.0,.04,-.06,.05,.1),(.75,1.04,.04,.42,.18,.11)][i]
    a=(np.arange(4)+.5)*P/8
    a=a+alpha*np.sin(2*a)/2
    er=np.c_[np.cos(a),np.sin(a),np.zeros(4)]
    ep=np.c_[-np.sin(a),np.cos(a),np.zeros(4)]
    ez=np.array([[0.,0,1.]]*4)
    mid=(major+swing*np.cos(2*a))[:,None]*er-swing*np.sin(2*a)[:,None]*ez
    C=er+tilt*np.sin(2*a)[:,None]*ep
    S=ez+tilt*np.cos(2*a)[:,None]*ep
    return pack(np.stack([mid,rad*S,rad*C],axis=1),1+spread*(np.cos(2*a)-np.cos(2*a[0])))
def start(i,out):
    z=seed(i)
    for st in [(3,12,24,64,68,1.,32,.03,.05,1e-4,5e-8),
               (5,14,28,80,80,.6,35,2e-4,.0002,3e-7,2e-11),
               (8,16,32,96,96,.15,45,4e-6,1.5e-5,3e-8,4e-14),
               (12,17,36,112,112,0,48,5e-7,1.2e-6,2e-9,1e-16),
               (16,18,36,112,128,0,54,1e-7,2e-6,2e-10,1e-18),
               (16,20,40,112,144,0,30,1e-7,9e-5,2e-10,1e-18)]:
        z=solve(z,out,*st,report=60)
    f=field(z,28,52,160,False)
    print('candidate',i,'J',float(f@f),flush=True)
if __name__=='__main__':
    for i in map(int,sys.argv[2:]):
        try:start(i,sys.argv[1]+str(i)+'.json')
        except Exception as exc: print('failure',i,exc,flush=True)
