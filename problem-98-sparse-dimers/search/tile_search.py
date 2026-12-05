"""Generate an integer variational state for a planar open tile using DMRG."""
import argparse
import json
import numpy as np
import quimb.tensor as qtn
from quimb.operator import HilbertSpace, SparseOperatorBuilder
from planar_tile import tile_bonds


def main():
    p=argparse.ArgumentParser()
    p.add_argument('width',type=int)
    p.add_argument('height',type=int)
    p.add_argument('out')
    p.add_argument('--chi',type=int,default=16)
    p.add_argument('--g',type=float,default=0.705)
    p.add_argument('--sweeps',type=int,default=6)
    args=p.parse_args()
    n=args.height*args.width
    d,plane=tile_bonds(args.width,args.height,(0,1))
    op=SparseOperatorBuilder(hilbert_space=HilbertSpace(range(n)),dtype='float64')
    for bonds,jval in ((d,1),(plane,args.g)):
        for i,j in bonds:
            op.add_term(jval,('sz',i),('sz',j))
            op.add_term(jval/2,('+',i),('-',j))
            op.add_term(jval/2,('-',i),('+',j))
    ham=op.build_mpo()
    start=qtn.MPS_rand_state(n,4,dtype='float64',seed=613)
    dmrg=qtn.DMRG2(ham,bond_dims=[8,args.chi],p0=start,cutoffs=1e-11)
    dmrg.solve(tol=1e-9,max_sweeps=args.sweeps,verbosity=0)
    mps=dmrg.state
    mps.permute_arrays('lrp')
    tensors=[]
    for i,a in enumerate(mps.arrays):
        if i==0:
            a=a[None,:,:]
        elif i==n-1:
            a=a[:,None,:]
        a=np.moveaxis(a,-1,0)
        vals=np.rint(4096*a/np.max(np.abs(a))).astype(np.int64)
        tensors.append(vals.tolist())
    with open(args.out,'w') as f:
        json.dump({'width':args.width,'height':args.height,'tensors':tensors},f,separators=(',',':'))
        f.write('\n')
    print('sites',n,'max_bond',args.chi,'energies',dmrg.energies,flush=True)


if __name__=='__main__':
    main()
