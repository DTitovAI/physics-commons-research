"""Exact coordinate checks of the two pivot weights and five-set identity."""
from itertools import combinations

def main():
    assert __debug__
    pivot=ordinary=0
    for t in range(3,13):
        for split in range(1,1<<(t-1)):
            def cut(u):
                return int(bool(split&u) and bool(u&~split))
            full=(1<<t)-1
            for i in range(t):
                bit=1<<i
                rest=full^bit
                opposite=(full^split) if bit&split else split
                b=opposite.bit_count()
                assert min(b,2*t-3-b)==b-int(b==t-1)
                assert cut(full)-cut(rest)==int(b==t-1)
                ordinary+=1
                if t>=6:
                    one=int(opposite==rest)
                    two=sum(opposite==(rest^(1<<j)) for j in range(t) if i!=j)
                    assert min(b,2*t-6-b)==b-4*one-2*two
                    pivot+=1
            if t==5:
                residual=sum(cut(full^(1<<j)) for j in range(t))-2*cut(full)
                edges=sum(cut((1<<i)|(1<<j)) for i,j in combinations(range(t),2))
                assert 2*residual==edges
            if t>=6:
                for i,j in combinations(range(t),2):
                    a,b=1<<i,1<<j
                    # Evaluate H as minus the split indicator.
                    assert -1+cut(full^a)+cut(full^b)-cut(full^a^b)==int((a|b) in (split,full^split))
    print('One-step star identities:',ordinary)
    print('Large-set pivot identities:',pivot)
    print('All five-point and pair-coefficient identities passed.')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O')
    main()
