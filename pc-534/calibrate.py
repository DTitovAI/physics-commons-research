"""Select a relaxation law from the low-load trajectory alone.

Pass a JSON file with just the calibration rate list and its applied load.
The C helper supports candidate selection. The official checker integrates
the chosen model with exact rounding.
"""
import argparse
import ctypes
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

FRAME=.004096


def observables(g,load):
    diff=(g[16:]-g[:-16])/(16*FRAME)
    stress=np.sort(load-.2625*diff)
    events=[]
    armed=g[0]<=2
    for i in range(1,len(g)):
        if g[i]<=2:
            armed=True
        elif g[i]>=5.5 and armed:
            armed=False
            events.append((i-1+(5.5-g[i-1])/(g[i]-g[i-1]))*FRAME)
    quarters=np.histogram(events,bins=np.linspace(0,4000*FRAME,5))[0]
    if len(events)<2 or min(quarters)<2:
        return None
    freq=(len(events)-1)/(events[-1]-events[0])
    return stress,freq


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('calibration',type=Path)
    ap.add_argument('--save',type=Path,required=True)
    args=ap.parse_args()
    candidate=json.loads(args.calibration.read_text())
    assert set(candidate)=={'load_micro_pa','shear_rate_micro_per_s'}
    assert candidate['load_micro_pa']==4774644
    load=candidate['load_micro_pa']/1e6
    obs,ofreq=observables(np.asarray(candidate['shear_rate_micro_per_s'])/1e6,load)
    rates=np.empty(4001)
    grid=np.arange(1,20481)*.0125
    activation=np.r_[0,np.round(np.exp(-(grid/5.1)**-.94),12)]
    results={}
    with tempfile.TemporaryDirectory() as tmp:
        libpath=Path(tmp)/'sim.so'
        subprocess.run(['cc','-std=c99','-O3','-shared','-fPIC',
                        str(Path(__file__).with_name('simulate.c')),'-o',str(libpath)],check=True)
        sim=ctypes.CDLL(str(libpath)).simulate
        ptr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
        sim.argtypes=[ctypes.c_double,ctypes.c_int,ctypes.c_int,ctypes.c_int,ptr,ptr]
        def evaluate(weights,tick):
            key=(*weights,tick)
            if key not in results:
                score=(10.,float('inf'),float('inf'))
                if sim(load,*weights,tick,activation,rates):
                    v=observables(rates,load)
                    if v:
                        stress,freq=v
                        loss=float(abs(obs-stress).mean())
                        df=abs(freq-ofreq)
                        # Both terms are dimensionless using the reference loss and
                        # frequency tolerances. The penalty prefers mild departures.
                        reg=.015*sum(((w-1000)/1000)**2 for w in weights)
                        score=(loss/1.164263+(.25*df/.183105)**2+reg,loss,df)
                results[key]=score
            return results[key]
        def rank(candidates,tick):
            return sorted(set(candidates),key=lambda w:(evaluate(w,tick),w))
        grid=range(0,4001,400)
        coarse=rank([(a,b) for a in grid for b in grid]+[(1000,1000)],128)[:5]
        mid=rank([(a+i,b+j) for a,b in coarse for i in range(-300,301,100)
                  for j in range(-300,301,100) if 0<=a+i<=4000 and 0<=b+j<=4000],64)[:5]
        fine=rank([(a+i,b+j) for a,b in mid for i in (-50,0,50)
                  for j in (-50,0,50) if 0<=a+i<=4000 and 0<=b+j<=4000],32)[:7]
        finalists=rank(fine+[(1000,1000)],16)
        chosen=min(finalists,key=lambda w:(max(evaluate(w,d)[0] for d in (32,16)),w))
        table=[{'weights':w,'d32':evaluate(w,32),'d16':evaluate(w,16)} for w in finalists]
    out={'dataset':'4.774644 Pa calibration only','measured_frequency_hz':ofreq,
         'calibration_sha256':hashlib.sha256(args.calibration.read_bytes()).hexdigest(),
         'simulations':len(results),'frozen_weights':chosen,'finalists':table}
    args.save.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out))
    sub=Path(__file__).parent/'submission'
    sub.mkdir(exist_ok=True)
    (sub/'model.json').write_text(json.dumps({'relaxation_weights':chosen})+'\n')


if __name__=='__main__':
    main()
