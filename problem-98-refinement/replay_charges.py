"""Rebuild and charge-test all 16 blocks for Physics Commons #277. No saved factors."""
import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
PIN = "2968ef7ef339c5229666f32baa0d55576b1d4b60"
INPUTS = {
    "bulk/bulk-parent.json": "d9c9c04666b166be2eb1e9a3c9982a57cfc25223735b50385c979d8f8a834149",
    "bulk/bulk.json": "0ee23f7f96ebd30081a67b45abccbc433960aa9049877c679bcb8a5319973825",
    "bulk/guide.json.gz": "0f22992d7017e7345a67a2f5f45d696e6714aa9abacc5c5865bcbad8f71cab82",
    "input/step-399.gz": "a0951ef9e5239feddb0c40da60145a739cbddcc3a61cecd215e7098f83c86d8f",
    "input/step-449.gz": "8289014a30e1e8369fe91d35c0abde90a94444afb98008f2f1c9b453dc6a1b0d",
    "input/step-499.gz": "ea0e2fcb984c0f397aeb0d09a1cdb6bd87fe02bf73ef6661c075b49ede562c55",
    "input/step-549.gz": "8731efb6cb2f27adb017fbc84bd39c04b361da3ff09a7541292525402f4bb7a9",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs():
    paths = {p.relative_to(ROOT).as_posix() for p in (ROOT / 'input').glob('step-*.gz')}
    assert len(paths) == 4 and paths == {n for n in INPUTS if n.startswith('input/')}
    assert {key: sha(ROOT / key) for key in INPUTS} == INPUTS


def charge_table(report, bound):
    assert report['full_positivity'] is True
    assert report['certificate_sha256'] == bound['certificate_sha256'] == INPUTS['bulk/bulk.json']
    assert bound['rebuilt_signed_blocks'] == 16 and bound['mutations_rejected'] == 5
    assert Fraction(bound['guaranteed_g']) == Fraction(615758, 10**6)
    assert Fraction(bound['gap_in_J']) == Fraction(8954533, 14270100000000)
    assert sum(b['dimension'] for b in report['blocks']) == 184754
    assert sorted((b['mask'], b['parity']) for b in report['blocks']) == list(product(range(8), (-1, 1)))
    rows = []
    for b in report['blocks']:
        n = b['dimension']
        bits = b['mask'].bit_count()
        assert n == (1715, 4719, 13156, 37037)[bits]
        p, = b['proofs']
        if n == 1715:
            assert p['method'] == 'integer_gram' and p['n'] == n
            m, k = p['margin'], 62 - p['scale_power']
        else:
            assert p['order'] == n and p['tile'] == 512
            assert p['positivity_recomputed'] is True and p['positive_definite'] is True
            m, k = p['min_integer_margin'], p['grid']
        d = b['denominator']
        assert d == report['common_denominator'] == 102400000000
        assert all(type(v) is int for v in (m, k, d)) and m > 0 and k >= 0
        # Physical floor m/(4 d 2^k) versus 218 b / 10^8.
        slack = m * 10**8 - 4 * d * (1 << k) * 218 * bits
        assert slack > 0, (b['mask'], b['parity'], slack)
        floor = Fraction(m, 4 * d * (1 << k))
        cost = Fraction(218 * bits, 10**8)
        assert floor - cost == Fraction(slack, 4 * d * (1 << k) * 10**8)
        rows.append(dict(mask=b['mask'], parity=b['parity'], dimension=n,
                         sector_sha256=b['sector_sha256'], matrix_sha256=b['sha256'],
                         d=d, k=k, m=m, integer_slack=slack, floor=str(floor),
                         charge=str(cost), surplus=str(floor - cost)))
    for mask in range(8):
        assert min(Fraction(r['floor']) for r in rows if r['mask'] == mask) == Fraction(bound['floor_by_mask'][mask])
    return rows


def main():
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit('Run python -B replay_charges.py NEW_DIRECTORY with assertions enabled')
    verify_inputs()
    out = Path(sys.argv[1]).resolve()
    out.mkdir(parents=True, exist_ok=False)
    proof, result = out / 'proof.json', out / 'bound.json'
    for name, args in [('exact.py', [out, proof]), ('audit.py', ['--report', proof, result])]:
        subprocess.run([sys.executable, '-B', name, *args], cwd=ROOT, check=True)
    verify_inputs()
    a, z = (json.loads(path.read_bytes()) for path in (proof, result))
    assert sha(proof) == z['proof_sha256']
    rows = charge_table(a, z)
    for r in rows:
        print('mask={mask} parity={parity:+} n={dimension} slack={integer_slack} surplus={surplus}'.format(**r))
    record = dict(input_commit=PIN, inputs=INPUTS, fresh_gram_checks=16, charge_checks=16,
                  proof_sha256=sha(proof), bound_sha256=sha(result),
                  factorization_peak_rss_bytes=a['peak_rss_bytes'], blocks=rows)
    (out / 'charges.json').write_text(json.dumps(record, indent=2) + '\n')
    print('PASS all 16 freshly rebuilt blocks have strictly positive charge surplus.')


if __name__ == '__main__':
    main()
