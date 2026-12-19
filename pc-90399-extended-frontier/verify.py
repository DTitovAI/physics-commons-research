"""Run the unmodified upstream program from an existing v1.1 checkout."""
from pathlib import Path
from hashlib import sha256
import subprocess,json,sys
def main(root):
    root=Path(root).resolve()
    base=Path(__file__).resolve().parent
    hashes={
        'checker.py':'9edea30ac1728c48d35248c69b58290d7ac796344c87ac860cc6349bffaa7a31',
        'spec.json':'472a5bc1dbdc98d1386d832924014405bfd09b2b40809dee2649280efd4a1015',
        'frontier/frontier_summary.json':'632e55a08799b71c9426bb04435cb7b4a67b53694a9ad66322c366816eeb7d15'}
    for f,h in hashes.items():
        if sha256((root/f).read_bytes()).hexdigest()!=h:
            raise ValueError(f)
    refs=json.loads((root/'frontier/frontier_summary.json').read_text())['points']
    reports={}
    jobs=[(a,a['file'].split('_N')[0]+'_opt.json',a['T'],a['N']) for a in refs]
    for label,T,N,ref in [('rx90_T29.375',29.375,292,30),('rx180_T33.25',33.25,352,34),
                          ('rx180_T42N512',42.,512,42)]:
        a,=[q for q in refs if q['T']==ref]
        jobs.append((a,label+'_opt.json',T,N))
    for a,name,T,N in jobs:
        p=base/name
        r=subprocess.run([sys.executable,'-B','checker.py','--spec','spec.json',
                         '--frontier','frontier/frontier_summary.json','--pulse',str(p)],
                         cwd=root,capture_output=True,text=True,check=True)
        obj=json.loads(r.stdout)
        if not (all(obj[k] for k in ('continuum_certified','passband_certified','stopband_certified',
                                      'hardware_ok','improves_frontier')) and
                  obj['N']==N and obj['duration_T']==T and T<=a['T'] and obj['target']==a['target'] and
                  obj['energy']<a['E']-.1 and a['file'] in [d['file'] for d in obj['improved_reference_points']]):
            raise ValueError(name)
        reports[name]=obj
    if len(reports)!=11:raise ValueError("Expected eleven pulses")
    print(json.dumps(reports,indent=2,sort_keys=True))
if __name__=='__main__':main(sys.argv[1])
