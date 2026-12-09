"""Negative controls for the two main certificates. Neither changes the original files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

base = Path(__file__).resolve().parents[1]
with TemporaryDirectory() as scratch:
    for verifier, filename in [('verify_pressure.py','pressure.json'),('verify_lower.py','mono-tube.json')]:
        data = json.loads((base/filename).read_text())
        if filename == 'pressure.json':
            data['endpoint_shift'] -= 10000000
        else:
            # Change the slope inside a cell while preserving both knot values.
            s = data['coefficients'][18][1]
            perturb = data['scale']//10**6
            s[1] += perturb
            s[2] -= perturb
        altered = Path(scratch)/filename
        altered.write_text(json.dumps(data))
        run = subprocess.run([sys.executable, '-B', verifier, str(altered)], cwd=base,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        diagnostic = run.stderr.strip().splitlines()[-1] if run.stderr else ''
        if run.returncode == 0 or not diagnostic.startswith('ValueError:') or not any(
                key in diagnostic for key in ('face','inward','excess','decreasing')):
            raise RuntimeError(f'unexpected control outcome for {filename}: {diagnostic}')
        print(f'Corrupted {filename} rejected: {diagnostic}')
