"""Replay the original main sweep with deterministic frontier stops and a chart tape.

Run on an already extracted v1.0.1 release from Zenodo 24451168. The bounds
and subdivision routines run unmodified. The two slice-38 stops compare each
open endpoint and its place in the stack to the archived data. For 39g/39h,
write every chart exclusion made after the geometric infeasibility test.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', HEPT_DUAL2='1')
import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    shard_stages=[f'38s{i}' for i in range(6)]
    parser.add_argument('stage', choices=['38a', '38b', '39g', '39h', *shard_stages])
    parser.add_argument('prefix', type=Path, help='output file prefix')
    parser.add_argument('--pilot-input', type=Path, help='locally generated open stack')
    parser.add_argument('--processed-before', type=int, default=0)
    parser.add_argument('--pilot-stop', type=int, default=0,
                        help='stop after a completed batch at or beyond this total')
    args = parser.parse_args()
    root = args.release.resolve()
    hashes = {'src/rig.py':'1ad0261beb059ca81f69fddca96199bfd8148dd808836fff676c6a825baecc9f',
              'src/bnb2.py':'9f4fb62823165b03a002d874285c43d3313c305f41bc8b739c3c07ae73bba9b4',
              'src/chart_excl.py':'304d874316cdb78304cf9c078e34ca7f6c8f49a163df1f947273ae32084b284d',
              'runs/f_w030.npy':'ced5a7aa9466085f72fb20ffe698897925a71f1d6666e5c24b77d383ff2da1df',
              'runs/dl_ref.json':'79d8402d24fa812c0b369fc733a882ac74e8ac5c49e21befc81cd8b06a7c2fc0',
              'runs/charts_w030c.json':'3237cf5447489b47a73584b16fde632ca76b510c3290214ae206351c7256f8f1',
              'runs/sweep_main_a1/open_38.npy':'0e58e965cdb9138a9577fb5cf49fbc2941bcdd603fc630c875546bde0cf14380',
              'runs/sweep_main_a1r/open_38.npy':'77e7b6f4a7572f1f23a1299ce7408556a7d6cde855b9f464a1e18f9320451da5'}
    for file, digest in hashes.items():
        if sha(root / file) != digest:
            raise ValueError(f'Unexpected release file: {file}')
    for key in tuple(os.environ):
        if key.startswith('HEPT_') and key != 'HEPT_DUAL2':
            del os.environ[key]
    sys.path.insert(0, str(root / 'src'))
    import bnb2
    from chart_excl import Charts
    data = root / 'runs'
    first = data / 'sweep_main_a1' / 'open_38.npy'
    second = data / 'sweep_main_a1r' / 'open_38.npy'
    angular = {'38a': (.76,.78), '38b': (.76,.78), '39g': (.792,.794), '39h': (.794,.796)}
    angular.update(dict.fromkeys(shard_stages,(.76,.78)))
    lo, hi = angular[args.stage]
    region = {'lo':[1.8019377358048,0,1.2,lo,-1e-12,-1e-12],
              'hi':[4.,2.,3.5,hi,.8975979010266552,.8975979010266552]}
    expected = {'38a':(4603973,first), '38b':(8049000,second)}
    stop, frontier = expected.get(args.stage, (None,None))
    if args.processed_before < 0 or bool(args.processed_before) != bool(args.pilot_input):
        raise ValueError('A continuation needs its starting count and the corresponding stack')
    if args.stage.startswith('39') and args.pilot_input:
        raise ValueError('A complete chart tape must start at the original root')
    seed = args.pilot_input or (first if args.stage=='38b' else None)
    if args.stage in shard_stages:
        if args.pilot_input or args.pilot_stop:
            raise ValueError('Shard replays start at their deposited roots')
        shard_files=[second.parent/f'shard38_{i}.npy' for i in range(6)]
        original_stack=np.load(second,allow_pickle=False)
        split_stacks=[np.load(p,allow_pickle=False) for p in shard_files]
        if any(s.shape!=(3330,6,2) or s.dtype!=original_stack.dtype for s in split_stacks):
            raise ValueError('Unexpected shard shape or data type')
        original_boxes=Counter(b.tobytes() for b in original_stack)
        shard_boxes=Counter(b.tobytes() for stack in split_stacks for b in stack)
        if original_boxes!=shard_boxes:
            raise ValueError('Shard multiset does not partition the second frontier')
        seed=shard_files[shard_stages.index(args.stage)]
    if seed:
        os.environ['HEPT_RESUME'] = str(seed.resolve())
    prefix = args.prefix.resolve()
    prefix.parent.mkdir(parents=True,exist_ok=True)
    output_stack = Path(str(prefix)+'.open.npy')
    output_tape = Path(str(prefix)+'.chart.gz')
    chart = Charts(data/'charts_w030c.json', data/'dl_ref.json')
    transfer = bnb2.FTrans(data/'f_w030.npy',3,2,mu=[-1.1684855e-12,-1.1684853e-12])
    real_infeasible = bnb2.infeasible
    real_inside = chart.inside
    processed = args.processed_before
    last_mask = None
    chart_count = 0
    tape = gzip.open(output_tape, 'xb',compresslevel=1) if args.stage.startswith('39') else None
    def track_geometric(boxes):
        nonlocal processed,last_mask
        last_mask, gaps = real_infeasible(boxes)
        processed += len(boxes)
        if (stop and processed >= stop) or (args.pilot_stop and processed>=args.pilot_stop):
            bnb2.STOP_REQ[0] = True
        return last_mask, gaps
    def track_charts(boxes):
        nonlocal chart_count
        result = real_inside(boxes)
        hits = result & ~last_mask
        count = int(hits.sum())
        if count and tape:
            tape.write(np.asarray(boxes[hits],dtype='<f8').tobytes())
        chart_count += count
        return result
    bnb2.infeasible = track_geometric
    chart.inside = track_charts
    bnb2.CHARTS = chart
    try:
        verdict = bnb2.run(transfer,region,1.5326754446782214,float('inf'),dump=str(output_stack))
    finally:
        if tape:
            tape.close()
    if chart_count != verdict.get('chart',0):
        raise ArithmeticError('Tape count and sweep count disagree')
    report = {'stage':args.stage,'start':sha(seed) if seed else 'original root',
              'processed_before':args.processed_before,'processed_total':processed,
              'sweep':verdict,'chart_boxes':chart_count,'stuck':verdict['stuck']}
    if stop and processed == stop:
        observed=np.load(output_stack,allow_pickle=False)
        archived=np.load(frontier,allow_pickle=False)
        report.update(archive_equal=np.array_equal(observed,archived),
                      output_digest=sha(output_stack),archive_digest=sha(frontier))
    if tape:
        report['tape_digest']=sha(output_tape)
    output = Path(str(prefix)+'.json')
    output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)
    if verdict['stuck'] or (stop and not args.pilot_stop and not report.get('archive_equal')):
        raise ArithmeticError('Root replay did not reproduce the requested frontier')
    if tape and not args.pilot_stop:
        leaves=sum(verdict[k] for k in ('infeasible','first','second','dual','chart'))
        if (not verdict['done'] or verdict['open'] or processed!=2*verdict['split']+1
                or leaves!=verdict['split']+1):
            raise ArithmeticError('Chart sweep did not cover the entire rooted binary tree')
    if args.stage in shard_stages:
        leaves=sum(verdict[k] for k in ('infeasible','first','second','dual','chart'))
        if (not verdict['done'] or verdict['open'] or chart_count
                or processed!=2*verdict['split']+3330 or leaves!=verdict['split']+3330):
            raise ArithmeticError('Shard does not close all 3,330 roots without chart exclusions')


if __name__=='__main__':
    main()
