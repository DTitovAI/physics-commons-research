"""Finite linear programs using direct wave-number physics, separate from the ball proof."""
from fractions import Fraction
from pathlib import Path
import json
import numpy as np
from scipy.optimize import linprog

base=Path(__file__).parent
reference=json.loads((base/'verification.json').read_text())
tangent=float(reference['x_switch'][0])
kd=lambda z: 7.44e-6*(1+z)**1.5
checked=[]
for label,brackets in reference['examples'].items():
    mean=float(Fraction(label))
    axis=np.unique(np.r_[np.geomspace(1e-4,1,800),mean,tangent])
    wave=1e4/axis
    kernel=np.exp(-2*(wave/kd(1e9))**2)-np.exp(-2*(wave/kd(2e6))**2)
    constraints=np.vstack((np.ones(len(axis)),axis))
    for sign,name in [(1,'heating_kernel_min'),(-1,'heating_kernel_max')]:
        lp=linprog(sign*kernel,A_eq=constraints,b_eq=[1,mean],bounds=(0,None),method='highs',
                   options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        assert lp.success
        value=lp.x @ kernel
        expected=float(brackets[name][0])
        assert abs(value-expected)<3e-9, (label,name,value,expected)
        assert abs(sum(lp.x)-1)<1e-9 and abs(lp.x @ axis-mean)<1e-9
        checked.append([label,name,round(value,8)])
print(json.dumps({'finite_lp_crosschecks':checked},indent=2))
