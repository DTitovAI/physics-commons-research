"""Parse the paper's alphabet data and both printed tables as an independent input."""
import re, itertools
from pathlib import Path
import model as M
from collections import Counter

def parsed():
    proof=Path(__file__).with_name('proof.md').read_text()
    assert all('## '+str(i)+'.' in proof for i in range(1,9))
    left,moves,_=re.findall(r'```text\n(.*?)\n```',proof,re.S)
    def split(s):
        names=set()
        for a in s.split():
            names.update(dict(D=M.D,P=M.P,J=M.J).get(a,[a]))
        return names
    after={}
    for s in left.splitlines()[1:]:
        x,y=re.split('  +',s.strip(),maxsplit=1)
        for a in split(x):
            assert a not in after
            after[a]=split(y) if y!='(empty)' else set()
    assert after==M.after
    assert set(re.search(r'count the letters `([^`]+)`',proof)[1].split())==M.one
    assert set(re.search(r'sixteen head letters `([^`]+)`',proof)[1].split())==set(M.heads)
    table=[]
    for s in moves.splitlines():
        if not s.strip():continue
        for entry in re.split(r' {6,}(?=[A-ZakrbILPSV])',s.rstrip()):
            entry=entry.replace('  or  ','|')
            row=entry.split('p=')[0]
            a,b=map(str.strip,row.split('->'))
            which=[x for x in 'ij' if x in row]
            for values in itertools.product('01',repeat=len(which)):
                mapping=str.maketrans(dict(zip(which,values)))
                z=int(entry.split('p=')[1].strip().translate(mapping)) if 'p=' in entry else 0
                for choice in b.split('|'):
                    table.append((tuple(a.translate(mapping).split()),tuple(choice.translate(mapping).split()),z))
    assert Counter(table)==Counter(M.rules),(set(table)-set(M.rules),set(M.rules)-set(table))
    print('manuscript and model agree on',len(after),'successor sets and',len(table),'moves with phases')
if __name__=='__main__':
    assert __debug__
    parsed()
