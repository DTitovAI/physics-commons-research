"""Reproduce two further full roots from the deposited ordinary and obtuse sweeps."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys

from check_coverage import COUNTERS, validate_forest

ROOTS = {'main': '6', 'obt': '31'}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    parser.add_argument('mode', choices=ROOTS)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    release = args.release.resolve()
    output = args.output.resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    tag = ROOTS[args.mode]
    source = release/'runs'/f'sweep_{args.mode}_a1'/f'k{tag}.log'
    log = source.read_text()
    expected = json.loads(log.splitlines()[-1])
    if 'env HEPT_RESUME' in log or expected['open'] or not expected['done']:
        raise ValueError('Control needs a complete original-root reference')
    env = {k:v for k,v in os.environ.items() if not k.startswith('HEPT_')}
    env.update(HEPT_MU='[-1.1684855e-12, -1.1684853e-12]', HEPT_DUAL2='1',
               OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    if args.mode == 'main':
        env['HEPT_CHARTS'] = 'runs/charts_w030c.json'
    else:
        env['HEPT_OBT4'] = 'runs/D5_nodes.npy,runs/D5_bins.json'
    command = [sys.executable,'src/bnb2.py','runs/f_w030.npy','3','2',
               str(expected['target']),'40000',json.dumps(expected['region'])]
    with output.with_suffix('.log').open('x') as transcript:
        subprocess.run(command,cwd=release,env=env,stdout=transcript,
                       stderr=subprocess.STDOUT,check=True)
    exact = json.loads(output.with_suffix('.log').read_text().splitlines()[-1])
    for key in ('region','target','open','done',*COUNTERS):
        if exact.get(key,0) != expected.get(key,0):
            raise ArithmeticError(f'{args.mode} {tag} disagrees with archived {key}')
    counts = {key:exact.get(key,0) for key in (*COUNTERS,'open','done')}
    validate_forest(counts,1)
    if counts['chart'] or not counts['done'] or counts['open']:
        raise ArithmeticError('Control left an unresolved box or used a chart')
    output.write_text(json.dumps({'mode':args.mode,'root':tag,'start':'original root',
                                  'reference_sha256':sha256(source.read_bytes()).hexdigest(),
                                  'region':expected['region'],'target':expected['target'],
                                  'all_primitive_counts_match':True,'sweep':counts},indent=2)+'\n')
    print(args.mode,tag,counts['processed'],'certified nodes')


if __name__ == '__main__':
    main()
