"""Run the three checks in fresh interpreters (in particular, separate precisions)."""
import sys, subprocess
from pathlib import Path
if not __debug__:
    raise RuntimeError('Use assertions')
root = Path(__file__).resolve().parent
for script in ('certificate.py','point.py','second.py'):
    print(script,flush=True)
    subprocess.run([sys.executable,'-B',str(root/script)],cwd=root,check=True)
