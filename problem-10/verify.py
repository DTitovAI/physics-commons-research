"""Exact arithmetic only. Check upper bounds, all cut multipliers and lower bounds."""
import argparse
import json
from universe import ROOT, TERM, RAYS, FULL, functions, universe, crossing, require, targets

def certify(r, h, length):
    names, tight, edges = universe(h)
    obj = json.loads((ROOT/'certificates'/f'{r}.json').read_text())
    caps, cuts, proofs = obj['caps'], obj['cuts'], obj['proofs']
    require(type(obj['ray']) is int and obj['ray']==r, 'wrong ray')
    require(len(caps)==len(edges)==len(proofs)-1, 'number of bounds')
    require(all(type(c) is int and c>=0 for c in caps), 'capacity type')
    require(all(type(m) is int and 0<=m<(1<<len(names)) for m in cuts), 'cut mask')
    known = set(tight)
    inc = [crossing(edges,m) for m in cuts]
    def combination(proof):
        d, pairs = proof
        require(type(d) is int and d>0, 'denominator')
        z = 0
        lhs = [0]*len(edges)
        for k,v in pairs:
            require(type(k) is int and 0<=k<len(cuts) and type(v) is int, 'multiplier')
            m = cuts[k]
            require(v>0 or m in known, 'negative multiplier on an unproved equality')
            z += v*h[m&FULL]
            for i in inc[k]:
                lhs[i] += v
        return d,lhs,z
    for j,cap in enumerate(caps):
        d, lhs, z = combination(proofs[j])
        require(z>=-d*cap and lhs[j]<=-d and max(lhs)<=0, f'cap proof {j}')
    d, lhs, z = combination(proofs[-1])
    # For a zero cap the edge is identically absent.
    require(all(c*v<=d for c,v in zip(caps,lhs)), 'price exceeds one')
    require(z==d*length, f'lower and upper bounds do not meet for {r}')
    may = [j for j,c in enumerate(caps) if c*lhs[j]==d]
    required = set(tight[:350]) | {cuts[k] for k,v in proofs[-1][1] if v>0}
    return names,edges,caps,may,required

def readgraphs():
    src = json.loads((ROOT/'submission'/'graphs.json').read_text())['graphs']
    require(tuple(g['ray'] for g in src)==RAYS, 'ray list')
    return {g['ray']:g['edges'] for g in src}

def main():
    cli = argparse.ArgumentParser()
    cli.add_argument('--targets', help='local path to the official input file, if available')
    cli.add_argument('--rays', type=int, nargs='+', default=RAYS)
    a = cli.parse_args()
    graphs = readgraphs()
    for r in a.rays:
        g = graphs[r]
        h = functions(g)
        if a.targets:
            require(h==targets(a.targets,r), 'individual cut mismatch')
        names,edges,caps,may,eq = certify(r,h,len(g))
        print(f'{r}  signatures={len(names)-7}  candidate edges={len(edges)}  '
              f'sharp lower bound={len(g)}  witness edges={len(g)}  PASS', flush=True)
    print('Compared every cut to the local task input.' if a.targets else
          'Checked minimality for each realized vector. Supply --targets for external vector comparison.')
if __name__=='__main__':
    main()
