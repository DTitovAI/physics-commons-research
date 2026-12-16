# PC-4935 · Deriving planon detection from plane charges

Denis Titov · Independent researcher

[Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4935). Proposed answer to all three questions in the periodic, untwisted shift model. Submitted for mathematical review as a **partial result** because the card does not spell out the microscopic and periodicity hypotheses. In particular we do not infer an arbitrary microscopic action or a full local generating rule just from equality of products.

1. [Model and stable circuit](proof.md). The finite obstruction group of matter plane profiles gives an explicit blocking and presentation construction. Compare the recent [CSS characterization, Section 7](https://arxiv.org/abs/2612.19382). The residue splitting and general circuit lifting have prior art.
2. [Both types of defects and the weight theorem](sectors.md). We deduce detection without a prior assumption of planon modularity. Under individual surjectivity, the proposed hierarchy is equivalent to the absence of further plane relations.
3. [Two obstructions to the geometric classification](geometry.md). This builds on [issue 886](https://github.com/OpenRSI-Foundation/physics-commons/issues/886). The five-plane test uses the motions of nontrivial quotient sectors after adjoining layers.
4. [Dependent plane generators](extension.md). Exact planarity, detection and foliation extend to finite periodic nonzero projections, using cyclic layers of possibly smaller order. The iff statement retains its separate hypothesis.

The internal check addressed the distinction between a direct sum of modules and a circuit, dual charges which do not lift from the full profile space, and layers which supply extra plane-mobile excitations. Independent review is requested especially for these points.

There is no checking program for this card. Run `python3 -B check.py` and `python3 -B cyclic.py` from this directory with assertions enabled. The first checks residue identities, branch products, cross ratios and adjoints of elementary shears. Group orders shown there use the proven basis formula. The second checks local carry identities and plaquette phases for cyclic layers. The [recorded output](checks.txt) is a set of finite diagnostics. Neither program certifies the infinite-lattice theorem.

See [development notes](log.md) and [selected technical trace](trace.jsonl). All work timestamps in this directory are UTC.
