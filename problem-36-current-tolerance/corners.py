"""Cross-check the extreme family-current cases including a failure of the improvement criterion with the unchanged verifier."""
import json,os,sys,subprocess,itertools,tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
def run(spec):
    radius,signs=spec
    c=json.loads(Path("submission/coils.json").read_text())
    raw=[i*(1+radius*s/1000000.) for i,s in zip(c['currents'],signs)]
    c['currents']=[i/raw[0] for i in raw]
    with tempfile.TemporaryDirectory() as root:
        (Path(root)/'coils.json').write_text(json.dumps(c))
        result=subprocess.run([sys.executable,sys.argv[1],root],capture_output=True,text=True,check=True)
    v=json.loads(result.stdout)
    assert v['valid']
    return dict(ppm=radius,signs=signs,Q=v['objective'],J1=v['coarse']['J'],J2=v['fine']['J'],
                milestone=v['milestone'],record=v['records_version'],runtime_warnings=result.stderr.count("RuntimeWarning"))
if __name__=='__main__':
    cases=[(260,p) for p in itertools.product([-1,1],repeat=4)]+[(261,(-1,-1,1,1))]
    with ThreadPoolExecutor(int(os.getenv('CASE_WORKERS','1'))) as pool:
        for out in pool.map(run,cases):
            print(json.dumps(out),flush=True)
