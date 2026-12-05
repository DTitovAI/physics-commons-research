"""Generate our witnesses and run an external, unmodified copy of the official checker."""
from pathlib import Path
import subprocess, sys, json, tempfile, hashlib
from concurrent.futures import ThreadPoolExecutor
from golay import N,basis

ROOT=Path(__file__).parent

def protocol(site,x,z):
    orig=[0]*(2*N);orig[site]=x;orig[N+site]=z
    return {'n':N,'stabilizers':[''.join(map(str,row)) for row in basis()[:10]],'origin':''.join(map(str,orig))}

def run(checker):
    origins=[(0,0,0)]+[(i,x,z) for i in range(N) for x in range(3) for z in range(3) if x or z]
    def check(origin):
        data=protocol(*origin)
        with tempfile.TemporaryDirectory() as directory:
            Path(directory,'protocol.json').write_text(json.dumps(data,indent=2)+'\n')
            proc=subprocess.run([sys.executable,'-I',str(checker),directory],capture_output=True,text=True,check=True)
        value=json.loads(proc.stdout.strip());assert value['valid'],value
        baseline=origin==(0,0,0)
        assert value['milestone']==('L2' if baseline else 'L1')
        assert value['acceptance_at_zero']==('1/1728' if baseline else '1/6912')
        return {'origin':data['origin'],'verdict':value},proc.stdout
    with ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(check,origins))
    assert len({json.dumps(r[0]['verdict'],sort_keys=True) for r in results[1:]})==1
    # Index 3 is the origin X on the first qutrit.
    assert origins[3]==(0,1,0)
    dest=ROOT/'submission';dest.mkdir(exist_ok=True);(dest/'protocol.json').write_text(json.dumps(protocol(*origins[3]),indent=2)+'\n')
    (ROOT/'check_output.txt').write_text(results[3][1]);(ROOT/'baseline_output.txt').write_text(results[0][1]);
    manifest={k:hashlib.sha256((checker.parent/k).read_bytes()).hexdigest() for k in ['check.py','check_data/zero_moments.cpp']}
    obj={'release':'be95b67d47489dbe972a2cbd52e68f862fc92a4e','checker_files_sha256':manifest,'branches':[r[0] for r in results]}
    (ROOT/'official-branches.json').write_text(json.dumps(obj,indent=1)+'\n')
    print(len(results),'official verdicts verified.');print(results[0][1]);print(results[3][1])
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
