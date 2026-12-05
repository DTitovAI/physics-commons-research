"""Replay the two numerical claims and their physical normalizations from the frozen files."""
import argparse,json
from fractions import Fraction as F
from pathlib import Path
from quadratic import enable
from certificate import make
from freeze import freeze
from gap import gap
from input_checks import check
from margins import evaluate
from vertical_bound import verify_chain
from verify_mixed import check_periodic_support
from verify_sectors import sector_proof
from energy_floor import run
from rescale_test import replay as check_rescaling


def read(d,name):
    return json.loads((d/name).read_text())


def replay(full):
    if not __debug__:raise RuntimeError('Run with Python assertions enabled.')
    enable();d=Path(__file__).resolve().parent
    g,G=F(read(d,'result-summary.json')['coupling']),F(63,100)
    tag=str(float(g)).removeprefix('0.')
    record=read(d,f'cell-{tag}.json');energy=read(d,'cell-energy-63.json')
    assert freeze(read(d,'search-unrestricted.json'),g)==record
    checks=[check(record),check(energy)]
    assert checks==read(d,'direct-checks.json')
    for cell,x in ((record,g),(energy,G)):
        assert check_periodic_support(make(cell,x))['minimum_even_sides']==[4,4,4]
    verify=sector_proof(record,g) if full else read(d,f'proof-{tag}.json')
    assert sum(b['n'] for b in verify['blocks'])==verify['central_dimension']==184754
    assert len(verify['blocks'])==16
    margin=gap(record,verify)
    assert F(margin['endpoint_gap'])>F(1,1000000)
    bounds=evaluate(margin,verify)
    assert F(bounds['three_sector_energy_lower'])>F(33,5000)
    assert F(bounds['parity_coherence_fraction'])>F(37,50)
    assert verify_chain()==read(d,'vertical-verdict.json')
    obstruction=check_rescaling(record,d/'rescaling-witness.json.gz')
    assert F(obstruction['root'])<G
    if full:
        floor=run(energy,F(1,30))
    else:
        floor=read(d,'floor-63.json')
    assert floor['ground_energy_per_spin_lower']=='-47/120'
    assert floor['potential_lowering_per_spin_at_most']=='1/60'
    assert all(b['margin']>0 for b in floor['blocks'])
    assert sum(b['n'] for b in floor['blocks'])==floor['central_dimension']==92375
    return dict(full_positivity_rerun=full,unrestricted_coupling=str(g),unique_ground_state=True,
                endpoint_gap=margin['endpoint_gap'],target_coupling=str(G),target_energy_floor='-47/120',
                target_energy_ceiling='-3/8',asymptotic_three_sector_slope_above='33/5000',
                conditional_planar_negativity_required='191/1512',checked_vacuum_columns=[q['physical_vacuum_columns_annihilated'] for q in checks])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--full',action='store_true');z=p.parse_args()
    print(json.dumps(replay(z.full),indent=2))
