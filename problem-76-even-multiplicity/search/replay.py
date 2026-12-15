"""Optional re-synthesis with python-sat 1.8.dev24, NumPy 2.3.5 and Python 3.12."""
from pathlib import Path
import json, os, sys, subprocess, tempfile, contextlib, io
from multipath import seeds, options, box
here=Path(__file__).resolve().parent
paper=here.parent
n=json.loads((paper/'triple.json').read_text())['n']


def run(stem):
    p=subprocess.run([sys.executable,'-B',str(here/(stem+'.py'))],
                     stdout=subprocess.PIPE,text=True,check=True)
    print(stem,p.stdout.splitlines()[0][:100])


def main():
    assert __debug__
    with tempfile.TemporaryDirectory() as tmp:
        original=os.getcwd()
        try:
            os.chdir(tmp)
            Path('work').mkdir()
            run('more')
            if n==7:
                run('extend')
                source=json.loads(Path('work/ext.json').read_text())
                chosen=[1,3,5,10,11,15,16,26,31,36,37,40,64,67,70,76,91,105,108,111,113,117,147,150,151,159,197]
                out=[]
                for j in chosen:
                    i,x,y,l,r,d,f=source[j]
                    out.append(dict(seed=i,X=x,Y=y,core_left=l,core_right=r,d=d[0],table=f))
                assert out==json.loads((paper/'boxes.json').read_text())
                print('all 27 one-path certificates recovered')
            else:
                from gadget import solve
                sys.path.insert(0,str(paper))
                from uniform import BOX
                with contextlib.redirect_stdout(io.StringIO()):
                    assert tuple(solve())==BOX
                print('one-path table recovered')
                run('trial')
            c=seeds(n)[1 if n==7 else 0]
            for l,r,ps in options(n,c,3):
                f=box(n,l,r,ps)
                if f is not None:
                    out=dict(n=n,core_left=l,core_right=r,paths=list(map(list,ps)),table=f)
                    assert out==json.loads((paper/'triple.json').read_text())
                    print('three-path certificate recovered')
                    return
            raise ArithmeticError('no finite map found')
        finally:
            os.chdir(original)


if __name__=='__main__':
    main()
