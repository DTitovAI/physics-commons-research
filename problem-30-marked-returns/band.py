"""Extra interval calculation, independent of scoring. Loads the authorized checker as a library."""
from pathlib import Path
from fractions import Fraction as F
import multiprocessing as mp,importlib.util,sys,json,os,hashlib
def check(b,msg):
    if not b: raise ValueError(msg)
def start():
    lib._init_worker(cert)
    # Use an interval in the energy input of the Taylor-model engine.
    # No code changes, no call to scoring, no change to the submitted files.
    eng=lib._G['eng']
    eng.twoE=(lib.fx_floor(2*lo,eng.Q),lib.fx_ceil(2*hi,eng.Q))
def one(i):
    src=[a for a,b in edges if b==i]
    dst=[b for a,b in edges if a==i]
    work=0
    if src:
        _,r,j,_=lib.run_inverse((0,i,None,src));work+=j
        for a in src:check(r[a][0],(a,i,r[a]))
    if dst:
        signs={}
        for tag in 'LRTBC':
            _,r,j,_=lib.run_task((0,i,tag,dst));work+=j
            for b in dst:
                check(r[b][0],(i,b,tag,r[b]))
                if tag=='L':signs[b]=r[b][1]
                if tag=='R':check(signs[b]*r[b][1]==-1,(i,b,'sign'))
    return len(src),len(dst),work
if __name__=='__main__':
    path,directory,radius,*opt=sys.argv[1:]
    connectors=opt==['connectors']
    check(not opt or connectors,'mode')
    spec=importlib.util.spec_from_file_location('interval_solver',path)
    lib=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    cert=lib.load(directory)
    h,edges=cert['hsets'],cert['edges']
    n=len(h)
    lo,hi=cert['E']-F(radius),cert['E']+F(radius)
    check(0<lo<hi<F(1,6),'section')
    for j,s in enumerate(h):
        check(lib.domain_ok(s,lo)[0],j)
        if not connectors:
            for t in h[:j]:check(lib.disjoint(s,t),'intersection')
    if not connectors:check(lib.entropy_info(n,edges)[0],'graph')
    with mp.get_context('fork').Pool(int(os.getenv("BAND_WORKERS","6")),initializer=start) as pool:
        a,b,work=map(sum,zip(*pool.imap_unordered(one,range(n))))
    check(a==b==len(edges),'coverage')
    print(json.dumps(dict(checker_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        centre=str(cert['E']),radius=radius,sets=n,edges=b,integrations=work,uniform=True,connectors_only=connectors)))
