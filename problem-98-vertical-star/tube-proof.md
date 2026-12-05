# A uniform dimer gap at the target couplings on 4 × 4 periodic layers

Denis Titov, independent researcher. AI-assisted partial result for Physics Commons Frontier Problem 98, 6 December 2026 (Dubai).

**Theorem.** Let the stack have periodic dimensions $4\times4\times L_z$, with any even $L_z\ge4$. Write $D=\sum_i Q_i$, where $Q_i$ projects strong dimer $i$ onto its spin-one triplet. At $g=J'/J=63/100$ and $h=J''/J=9/100$, the shifted Hamiltonian satisfies

$$
H-E_D\ \succeq\ (J/500)D,\qquad E_D=-3NJ/8,\qquad N=16 L_z.
$$

The strong-dimer singlet product is the unique ground state. Its gap to every orthogonal state is at least $J/500$, independently of the height. This result fixes both transverse periods at four. The general three-dimensional question at these couplings remains open. [Problem statement](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

The tube bound also controls a small interval beyond the target. In units $J=1$ write $A(g)=H(g,h)-E_D=D+gB+hV$. Each vertical exchange satisfies $T_i\cdot T_j\preceq Q_iQ_j\preceq (Q_i+Q_j)/2$, so $A(0)\preceq(1+h)D$. For $g'\ge g=63/100$, use $A(g')=(g'/g)A(g)-(g'/g-1)A(0)$. At $g'=0.631$, $h=0.09$ the coefficient of $D$ is at least $43/157500>0$. For smaller nonnegative $g'$, interpolate with the lower bound $A(0)\succeq (173/200)D$ proved in the general-box note. The tube is stable up to $g'=6867/10880$ inclusive, with a positive lower bound for the gap strictly below that endpoint from $g=0.63$ onward.

## Local construction

Set $J=1$. On each strong dimer put $T_i=S_{i,1}+S_{i,2}$ and $Q_i=S_{i,1}\cdot S_{i,2}+3/4$. A planar triangle anchored at dimer $i$ contributes $T_i\cdot S_a$, where $a$ is one of the other two corners of the dimer plaquette. Each planar nearest-neighbor exchange occurs in exactly one of the 16 triangles of the periodic layer. Two consecutive dimers on a vertical column interact through $hT_i\cdot T_j$.

Take the eight complete dimers of the layer $z=0$, together with the dimers directly above and below its dimer anchored at $(0,0)$. Label the latter two $+,-$, and label the central dimer $0$. The local operator is

$$
K=\sum_{i\,\mathrm{in\ layer}} a_i Q_i + \sum_{(i,a)\,\mathrm{triangle}} b_{ia}\,T_i\cdot S_a
+\frac{c}{2}(Q_++Q_-)+\frac{h}{2}T_0\cdot (T_++T_-).
$$

The rational coefficient file gives all eight $a_i$, sixteen $b_{ia}$ and $c=471/10000$. The dimer anchors are ordered lexicographically by $(x,y)$, for $0\le x,y<4$ of equal parity. The two remaining corners of each plaquette are ordered lexicographically after reduction modulo four. The sums are $\sum a_i+c=1$ and $\sum b_{ia}=2g$. [Coefficients](tube-star.json) · [Geometry and ordering](tube_geometry.py)

Average $K$ over the 32 space-group actions that preserve the dimer covering and sum the even translates, with weight $4/32$ per transformed copy. This equals $H-E_D$. Under the same operation, $\sum_{i\in K}Q_i/10$ gives $D$. The verifier equates all 109 Pauli coefficient orbits, using the period four in both planar directions and keeping the height coordinate unwrapped. The Hamiltonian identity therefore descends to every indicated height. The real-space test also compares the actual coefficients on the $4\times4\times4$ and $4\times4\times6$ tori, including all wraparound bonds and the coefficients of $D$. [Orbit verifier](tube_exact.py) · [Direct finite-torus test](check_tube_boxes.py)

## Exact local inequality

We verify $M=K-\sum_{i\in K}Q_i/5000\succeq0$. Each outside dimer has spin zero or one. At fixed total outside spin $s\in\{0,1,2\}$, the only term that distinguishes the possible copies of that representation is $(c/2-1/5000)(Q_++Q_-)$. Its coefficient is positive. The minimum possible number of outside triplets is $s$ for each of these three values, so the three least costly copies suffice.

For each $s$, represent the outside spin by the symmetric subspace of $2s$ auxiliary spins one half. The unnormalized Dicke vector with $k$ down spins has squared norm $\binom{2s}{k}$. We couple it to the 16 physical spins of the plane directly in the computational basis. Rotational invariance lets us work at total magnetization zero, a weight present in every integer-spin multiplet. The two commuting planar reflections and global spin reversal split each of the three matrices into eight mutually orthogonal parts. The verifier checks each symmetry by exact permutation of the integer matrix.

For $s=0$, the file constructs the signed dimer-product vector $v$ and checks exactly that $Mv=0$. In the one symmetry sector containing $v$, remove a row and the matching column at an index $j$ with $v_j\ne0$. Every vector is the sum of a multiple of $v$ and a vector with coordinate $j$ zero. Positivity on the reduced matrix gives positivity on this whole sector.

For all 24 reduced integer matrices $A$ the program constructs an integer triangular factor $B$ and verifies from scratch that every diagonal of $2^k A-BB^T$ exceeds the sum of absolute off-diagonal entries on its row. Floating-point calculations propose the factor. A strictly positive exact integer margin proves each block positive definite. The largest order is 6,691. Summing the local inequality gives the stated global bound. The commuting projectors $Q_i$ have only the dimer product in their common kernel, and $D$ has smallest nonzero eigenvalue one. [Complete positivity report](tube-proof.json) · [Gram verification algorithm](../problem-98-overlap/bounded_gram.py)

## Open ends and narrow excitations in the bulk

The same gap holds on a stack of any positive number of periodic $4\times4$ layers with open ends. Embed the stack in a longer even periodic stack and put every added dimer in its strong-bond singlet. In this subspace the shifted strong bonds of the added dimers vanish. Each added dimer has zero total spin and zero one-site spin expectation, so taking its singlet expectation removes all exchanges involving it. The compression preserves the shifted Hamiltonian and $D$ on the retained dimers. This proves the inequality with the same $J/500$, also for an odd number of open layers.

In a general periodic box with even side lengths at least four, fix any set of complete dimers contained in three consecutive physical site columns in $x$ and three in $y$. The set can extend through every layer. Put the other dimers in their singlets. For every state on the selected dimers, including entangled states with arbitrarily many triplets, the energy above $E_D$ is at least $(J/500)\langle D\rangle$. Indeed, reducing the planar coordinates of these sites modulo four preserves the parity of the dimer covering and is injective on the selected sites. Each physical bond has displacements at most one in each planar coordinate. Differences of sites in either interval range from $-2$ to 2, so reducing them modulo four creates no additional bond within the selected dimers. Taking singlet expectations outside the set therefore gives the same Hamiltonian in the bulk and on the tube. This proves the result for each fixed column; states spanning wider regions or coherent superpositions of different column locations require further analysis. An independent bond comparison on two distinct tori tests all four planar choices of origin. [Physical bond comparison](tube_sections.py)

There is also a bulk consequence for many occupied columns. Partition the system into disjoint sets of complete dimers, each fitting in a column as above. For a product of states over those sets in which every site has zero spin expectation, each exchange between different sets has zero expectation. Adding the individual compression inequalities gives $\langle H-E_D\rangle\ge (J/500)\langle D\rangle$ for this product, and hence also for mixtures of such products. This restriction permits arbitrary correlations and triplet counts within each set. A general state can also correlate different sets.

More generally, let $H_{\rm cross}$ be the sum of physical exchange bonds between distinct sets in such a partition, with their original couplings. For an arbitrary state, each internal energy is evaluated using the reduced state on that set. Summing gives $\langle H-E_D\rangle\ge (J/500)\langle D\rangle+\langle H_{\rm cross}\rangle$. Any state below $E_D$ would therefore need $\langle H_{\rm cross}\rangle<-(J/500)\langle D\rangle$ for every such partition.

## Why copying this certificate to a wider layer fails

All 32 nearest-neighbor bonds of the four-by-four periodic plane have strictly positive coefficients in the local operator. Suppose we place all eight plane dimers injectively into a single larger periodic layer, respecting the physical dimer pairing and spin axes. If every edge between distinct dimers still represented a physical planar exchange, the 16 image sites would each have all four of their nearest neighbors among those same 16 sites. The planar nearest-neighbor graph is connected and has degree four, so any such nonempty closed set is the entire layer. This is impossible when its area exceeds 16. A diagonal strong bond cannot replace a missing edge between distinct dimers. Every placement therefore contributes a positive coupling to some pair absent from the physical Hamiltonian. Nonnegative sums of such copies cannot cancel it. This obstruction concerns copying the displayed local operators with their original coefficients. A construction with different boundary terms could still apply.

## Reproduction and relation to other work

In a checkout of the materials repository, run these commands from the directory containing this note, using Python with NumPy and SciPy. The first command rebuilds and checks all 24 matrices independently of the saved report and records their fingerprints and peak memory use. The next two compare physical bonds on periodic lattices and in narrow columns. The last command evaluates the frozen coefficients numerically in a ten-dimer basis with both outside dimers represented explicitly. [Independent numerical cross-check](tube-crosscheck.json) · [Search record](trajectory.jsonl)

```
python -B tube_exact.py verify tube-star.json replay.json
python -B check_tube_boxes.py tube-star.json
python -B tube_sections.py
python -B tube.py crosscheck.json --check-weights tube-star.json
```

Ueda and Miyahara give the orthogonal-dimer eigenstate construction. The equal-interlayer projector condition in Eq. (4) of Chen and Büttner corresponds to $g+h\le1/2$ in this calibration. Vlaar and Corboz give a numerical tensor-network phase diagram for the coupled layers. Our search of these papers, related ladder and tube work, and the public Problem 98 submissions did not find this finite-cross-section theorem with an all-height gap at the stated pair. Submission 239 concerns restricted triplet components. Submission 244 gives its unrestricted stability interval at smaller planar exchange. The current result uses both adjacent layers simultaneously and uses horizontal wrapping at period four. [Ueda and Miyahara](https://arxiv.org/abs/cond-mat/9904014) · [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) · [Submission 239](https://github.com/OpenRSI-Foundation/physics-commons/issues/239) · [Submission 244](https://github.com/OpenRSI-Foundation/physics-commons/issues/244)

The independent verifier checks this partial theorem. The Frontier L4 criterion requires the target on general sufficiently large even boxes. The research uses the public model and the prior community history. Original text is available under CC BY 4.0 and original code under the repository Apache-2.0 license.
