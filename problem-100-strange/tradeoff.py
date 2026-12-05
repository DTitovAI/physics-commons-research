"""Exact optimal one-round acceptance with stochastic branch selection at stated fidelity."""
from fractions import Fraction as Q
from pathlib import Path
import json
from verify import ratio

ROOT=Path(__file__).parent

def frontier(data,noise,cap):
    prof=[ratio(p['D'],p['F'],noise) for p in data['profiles']]; choices=[]
    for menu in data['syndrome_options']:
        i=min(menu['profiles'], key=lambda k:prof[k][0]);error,p=prof[i]
        choices.append((error,i,p,menu['syndromes']))
    assert sum(p*count for _,_,p,count in choices)==1
    prob=weighted=Q(0);used=[]
    for error,i,p,count in sorted(choices):
        mass=p*count
        if error>cap:mass=min(mass,(cap*prob-weighted)/(error-cap))
        if mass<=0:break
        used.append({'profile':i,'syndromes':count,'fraction':str(mass/(p*count))})
        prob+=mass;weighted+=mass*error
    assert prob==0 or weighted<=cap*prob
    return {'accepted_outcomes':used,'probability':str(prob),'expected_copies':str(11/prob),'conditional_error':str(weighted/prob)}

if __name__=='__main__':
    data=json.loads((ROOT/'profiles.json').read_text());r=frontier(data,Q(1,100),Q(1,1000));print('Optimal copies',float(Q(r['expected_copies'])),'success',float(Q(r['probability'])));print(r['accepted_outcomes']);(ROOT/'one-round-optimum.json').write_text(json.dumps(r,indent=1)+'\n')
