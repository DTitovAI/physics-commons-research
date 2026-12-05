"""Fix rational coefficients and prove the global identity and local positivity."""
import argparse
import json
from fractions import Fraction
from pathlib import Path

from quadratic import enable
from freeze import freeze
from gap import gap


def write_json(path, result):
    path.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('coupling', type=Fraction)
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError('This verification uses Python assertions')
    enable()
    incoming = json.loads(args.source.read_text())
    cell = incoming if 'rational_certificate' in incoming else freeze(incoming, args.coupling)
    assert Fraction(cell['rational_certificate']['g']) == args.coupling
    from verify_sectors import sector_proof
    proof=sector_proof(cell,args.coupling)
    margin = gap(cell, proof)
    tag = str(float(args.coupling)).replace('0.', '')
    for key, value in [('cell', cell), ('proof', proof), ('gap', margin)]:
        write_json(args.directory / f'{key}-{tag}.json', value)
    print('exact positive blocks', len(proof['blocks']), 'g', proof['g'], 'gap', margin['endpoint_gap'], flush=True)
