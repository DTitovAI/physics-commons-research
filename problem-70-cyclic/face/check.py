"""Run all verification scripts from this directory with Python 3.12."""
from pathlib import Path
import os,sys,subprocess
if not __debug__: raise RuntimeError("Assertions required")
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
for script in ['slice.py','slack.py','limits.py','edge.py','crosscheck.py','stress.py']:
 print('---',script,'---',flush=True)
 subprocess.run([sys.executable,'-B',script],cwd=Path(__file__).resolve().parent,env=env,check=True)
