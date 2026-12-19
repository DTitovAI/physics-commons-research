"""Capture a scientific session's commands and outputs in a local append-only technical log."""
import datetime,subprocess,sys,json,pathlib,hashlib
def emit(**data):
    with open('run.jsonl','a',encoding='utf8') as f:
        f.write(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat().replace('+00:00','Z'),**data),ensure_ascii=False)+'\n')
command=sys.stdin.read()
if not pathlib.Path('run.jsonl').exists():
    emit(event='input',sha256=hashlib.sha256(pathlib.Path('input.md').read_bytes()).hexdigest())
emit(event='request',command=command)
r=subprocess.run(['/bin/sh','-s'],input=command,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env={'PATH':'/usr/bin:/bin','TZ':'UTC','LC_ALL':'C','PYTHONDONTWRITEBYTECODE':'1'})
emit(event='result',status=r.returncode,stdout=r.stdout,stderr=r.stderr)
print(r.stdout,end='');print(r.stderr,end='',file=sys.stderr)
sys.exit(r.returncode)
