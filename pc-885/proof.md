# A pairwise epistemic model for arbitrary finite quantum measurement sequences

## Claim and the operational question

[Physics Commons PC-885](https://openrsi.foundation/openrsi-physics/#commons/p/PC-885) asks whether a model can give two distinct pure preparations a common ontic component of positive mass, reproduce every finite-outcome POVM, and reproduce all joint probabilities of arbitrary finite sequences of Lüders projective measurements using outcome-dependent Markov kernels. We give a construction in every finite dimension $d\ge2$, including $d=3$. Fix **one** nonorthogonal pair of distinct pure density matrices $P,Q$. All other pure preparations are included in the same model. For this pair the construction attains the largest common mass allowed by ordinary equal-prior binary discrimination:

$$u=1-\tfrac12\|P-Q\|_1=1-\sqrt{1-\operatorname{tr}(PQ)}.$$

A second construction below yields **one model in each dimension in which every pair of nonorthogonal pure preparations has positive ontic overlap**. The single-pair sharp value above is attained in the first construction.

The specification here is operational equality of sequential statistics. The representation is contextual. A postselected laboratory procedure and a fresh preparation that produce the same quantum state can produce different hidden-state laws. An axiom requiring identical hidden-state laws for all such procedures would be a stronger problem. The construction also uses actual disturbance at measurement and makes no independent-composition assumption for separately prepared systems.

## A mass that can be carried through any next instrument

For positive semidefinite, subnormalized matrices $A,B$ define

$$h(A,B)=\tfrac12[\operatorname{tr}A+\operatorname{tr}B-\|A-B\|_1].$$

The triangle inequality and $\|A-B\|_1\ge |\operatorname{tr}A-\operatorname{tr}B|$ imply $0\le h\le\min(\operatorname{tr}A,\operatorname{tr}B)$. Let $\{\mathcal I_j\}$ be a finite instrument with trace-preserving sum, and set $A_j=\mathcal I_j(A), B_j=\mathcal I_j(B)$. Then

$$\sum_j h(A_j,B_j)\ \ge\ h(A,B). \tag{1}$$

Indeed write $A-B=D_+-D_-$ for its positive and negative parts. Each output norm is at most $\operatorname{tr}\mathcal I_j(D_+)+\operatorname{tr}\mathcal I_j(D_-)$. Summing gives $\|D_+\|_1+\|D_-\|_1=\|A-B\|_1$. This proves (1) simultaneously for all present measurement choices.

For $0\le s\le h(A,B)$ distribute this common mass among outcomes by

$$s_j=s\frac{h(A_j,B_j)}{\sum_k h(A_k,B_k)}.$$

When the denominator vanishes all $s_j$ are zero, since (1) implies $s=0$. Thus $\sum_j s_j=s$ and $0\le s_j\le h(A_j,B_j)$ at every step. The choice uses the current instrument alone. It defines one rule for all future experimental choices.

## A single hidden-state space and a Markov rule

Use a disjoint union of an ordinary tag with a density matrix $R$, and triples $(A,B,s)$ with a tag $C,L,$ or $R'$ and $0\le s\le h(A,B)$. These are finite-dimensional Borel spaces (the prime distinguishes the right tag from a density matrix). The tag $C$ contains exactly the same pair of hypothetical matrices and the same value of $s$ for the two preparations. It contains no record of which preparation was used.

At the triple calculate the following local masses and probabilities:

| Tag | Current mass $m$ | Unconditional child mass $m_j$ |
|---|---:|---:|
| $C$ | $s$ | $s_j$ |
| $L$ | $\operatorname{tr}A-s$ | $\operatorname{tr}A_j-s_j$ |
| $R'$ | $\operatorname{tr}B-s$ | $\operatorname{tr}B_j-s_j$ |

The response probability at that hidden state is $m_j/m$ when $m>0$. Nonnegativity and normalization follow from (1) and trace preservation. After outcome $j$ update deterministically to the same tag with the tuple $(A_j,B_j,s_j)$. A zero-mass tag can be assigned any normalized response, for example probability one on the first outcome; a zero-probability branch is never reached. On the ordinary tag use the Born response and normalized quantum update. Matrix operations, trace norm, tagged case splits and division on a positive denominator are Borel, so these are measurable kernels.

For the direct preparation $P$, at the initial tuple $(P,Q,u)$ choose $C$ with probability $u$ and $L$ with probability $1-u$. For $Q$, choose $C$ with probability $u$ and $R'$ otherwise. For any other pure input use its ordinary tag. These give fixed direct preparation measures for all rays. At an arbitrary history $h$ reached with the first preparation the two *unconditional* tag masses are $s_h$ and $\operatorname{tr}A_h-s_h$. With the second they are $s_h$ and $\operatorname{tr}B_h-s_h$. Multiplication by the corresponding conditional responses gives exactly the same invariant at every child. Induction proves that the observed probability of every finite history is $\operatorname{tr}A_h$ or $\operatorname{tr}B_h$, respectively, including when later settings depend on previous outcomes. This proves the joint law without a predetermined measurement schedule. The Markov update never consults an external preparation label or a future measurement.

Take $\mathcal I_j(X)=\Pi_jX\Pi_j$ for a Lüders measurement, with arbitrary projector ranks. For an arbitrary finite POVM with effects $E_j$ one may choose $\mathcal I_j(X)=\sqrt{E_j}X\sqrt{E_j}$; if an implementation specifies its instrument, that instrument can be used directly. Classically randomizing devices can be modeled by sampling the device first, and a recorded result can be forgotten by marginalization. Equal observed statistics need not identify the underlying transformations. Unitary steps also fit as one-outcome instruments. Thus the stated measurement and update requirements are met.

The model can also use the canonical direct preparation law after **every rank-one Lüders outcome**. Keep the outcome probabilities just defined. Upon observing a rank-one projector $D$, sample the next hidden state from the direct preparation law for $D$, independently of the incoming tag. Every input that can give this outcome has normalized quantum posterior $D$. Thus the probability of a future history is its Born probability from $D$. Cutting any finite history at the first such outcome proves the claim by induction on the number of resets. This replacement works for both the single-pair construction and the all-pairs construction below. It enforces equality with fresh preparation for this class of outcomes. Degenerate outcomes in general retain preparation memory. Repreparation following a rank-one outcome is a known update rule. [Ruebeck et al., §2.3](https://arxiv.org/html/1812.08218v3)

## Sharpness and a qutrit stress test

For any hidden model the mass of a common submeasure is bounded by $\sum_j\min(p_j,q_j)$ for every measurement, since the common part yields the same subdistribution for both inputs. Measuring the positive and nonpositive spectral subspaces of $P-Q$ gives $\sum_j\min(p_j,q_j)=1-\tfrac12\|P-Q\|_1$. The construction has a single shared atom of exactly this size. This optimality concerns this one pair and this discrimination criterion.

Let $|p\rangle=e_0$, $|q\rangle=(4e_0+3e_1)/5$ in a qutrit. The common hidden atom has probability $2/5$ in either preparation. An important obstruction in the literature arises if a common hidden state can emit an outcome that would send the two possible inputs to orthogonal quantum states. Our response to every such outcome is zero, since $h$ for orthogonal positive matrices vanishes. For an explicit nontrivial test take

$$b=(3e_0+e_1)/\sqrt{10},\qquad v=\sqrt{8/9}\,b+e_2/3,\qquad S=I-|v\rangle\langle v|.$$

Both inputs give this rank-two outcome with probability $1/5$, and $\langle p|S|q\rangle=0$. Its common mass is zero. The complement gives identical normalized posteriors and carries the entire original $2/5$ common mass. More generally, as the mass invariant shows, a positive shared branch is compatible with both postselected preparation procedures even if its hidden-state law differs from a fresh direct preparation. This addresses the support condition for postselection.

## One model covering every nonorthogonal pair

Take pure anchors $P,Q$ and an operator-norm radius $\eta>0$ with $h(P,Q)>d\eta$. A patch $K$ is the union of the two open operator-norm balls of radius $\eta$ around these anchors, restricted to pure density matrices. All direct preparations in $K$ can share a single initial atom of mass $h(P,Q)-d\eta$, with the same causal rule for every preparation in the patch.

To see this, initialize three common matrices $(A,B,Y)=(P,Q,I)$. Each outcome applies the same instrument map to all three. At any history use the common capacity

$$g(A,B,Y)=[h(A,B)-\eta\operatorname{tr}Y]_+.$$

For every history of a preparation $\rho\in K$, let $R$ be its (subnormalized) physical density matrix after the same operations. Initially $\rho\succeq P-\eta I$ or $\rho\succeq Q-\eta I$. Positivity of a composed operation preserves the corresponding inequality. Since $h\le\min(\operatorname{tr}A,\operatorname{tr}B)$ and $R\succeq0$, this gives $g\le\operatorname{tr}R$ simultaneously for every member of the patch. Also

$$\sum_j g(A_j,B_j,Y_j)\ \ge\ [\sum_j h(A_j,B_j)-\eta\sum_j\operatorname{tr}Y_j]_+\ \ge\ g(A,B,Y).$$

Allocate $s_j$ proportionally to the child capacities $g_j$ (the same zero rule applies). Use a common tag carrying $(A,B,Y,s)$ and a residual tag with the additional matrix $R$. The common probabilities are $s_j/s$, and the residual probabilities are $(\operatorname{tr}R_j-s_j)/(\operatorname{tr}R-s)$. Every child residual mass is nonnegative, and the sum of child residuals equals the parent residual. Update $R$ only on the residual tag. Outside the patch use an ordinary Born tag. The previous induction now gives the correct Born probability at every history for each of the continuum of inputs. In particular the common tag is not secretly indexed by the actual input.

For a residual tag take the state space given by $A,B,Y,R\succeq0$, $0\le s\le g(A,B,Y)$, and either $R\succeq A-\eta Y$ or $R\succeq B-\eta Y$. These are Borel conditions in matrix entries. They hold at preparation and are preserved by every child update. This choice defines normalized kernels on the entire stated residual space, including unreachable zero-mass tags by the convention above.

Finally take a countable dense family of pure projectors (normalize nonzero vectors with rational real and imaginary coordinates). Enumerate all ordered pairs of these anchors and positive rational radii passing the strict inequality. At a direct preparation choose patch number $k=1,2,\ldots$ with probability $2^{-k}$ independently of the input, and run that patch's model, keeping $k$ in the tags. The tag space is a countable union of finite-dimensional Borel spaces and membership in a patch is an open condition. The mixture defines one fixed measurable direct preparation law for each pure state. Every nonorthogonal pair lies in such a patch: its own binary capacity is strictly positive, capacity is continuous, and one can choose a small rational radius and then sufficiently close anchors. Both preparation laws then give mass $2^{-k}(h(P_k,Q_k)-d\eta_k)>0$ to the very same atom. Conversely perfectly distinguishable states cannot overlap, by the measurement bound above. This proves exactly which pairs overlap in this model. No positive uniform mass over all nonorthogonal pairs is asserted.

### A basis-independent version with a quantitative lower bound

One may instead draw the anchors $P,Q$ independently from the unitarily invariant pure-state distribution, put $\eta=h(P,Q)/(2d)$, and run the patch above. The event $h(P,Q)=0$ has measure zero; use the ordinary tag there. The hidden state stores $\eta$ and the current matrices. It need not keep a separate record of the initial coordinate system or anchor labels. Conjugating all current matrices by a unitary is a deterministic transformation; invariance of the anchor law makes the direct preparation measures covariant under it. The space of hidden states contains several matrices and a tag. It is larger than the single-ray space in the symmetry condition of Aaronson et al.

For two specified nonorthogonal preparations $P_*,Q_*$ write $h_*=h(P_*,Q_*)>0$ and $t=h_*/[4(d+1)]$. Restrict the anchor integral to $\|P-P_*\|_\infty<t$, $\|Q-Q_*\|_\infty<t$. Pure projectors obey $\|P-P_*\|_1=2\|P-P_*\|_\infty$, since a nonzero difference has two opposite eigenvalues. The triangle inequality gives $h(P,Q)\ge h_*-2t$ and hence $\eta>t$. Both inputs belong to this patch and contribute the identical common-tag component of weight $h(P,Q)/2$. Each anchor ball has Haar probability $t^{2(d-1)}$: the squared first coordinate of a normalized complex Gaussian vector has the $\mathrm{Beta}(1,d-1)$ distribution (one exponential divided by the sum of $d$ independent exponentials). Integrating a common submeasure on this event yields

$$\omega(\mu_{P_*},\mu_{Q_*})\ \ge\ \tfrac12(h_*-2t)t^{4(d-1)}>0,$$

where $\omega$ is the maximal mass of a measure dominated by both laws. Pushforward of the common anchor measure gives an actual common submeasure, even though an individual anchor pair has Haar measure zero. The same causal kernels apply after every subsequent measurement.

## Relation to prior work and scope

The trace-distance formula and its operational bound come from quantum state discrimination. Aaronson, Bouland, Chua and Lowther already constructed nonsymmetric pairwise epistemic models for single basis measurements; their use of nearby states and a countable mixture is also a predecessor of our patch argument. The additional ingredient here is a capacity that can be propagated through an arbitrary instrument, including on every neighborhood in the mixture, with explicit common and residual responses. Ruebeck, Lillystone and Emerson showed that previously studied models encounter specific state-update obstructions. Their support is defined over preparation procedures, including postselections. The present construction permits preparation contextuality on precisely those histories. The hidden state retains substantial quantum data. This result gives a mathematical existence answer to the public question. Its content concerns probabilities of single-system experiments.

Tezzin, Amaral and Hance derived a no-go theorem for a counterfactual account in which learning an outcome updates the law of the original ontic state by classical conditional probability. The experiment specified in PC-885 permits an outcome-dependent Markov disturbance. The instrument changes the matrices in our hidden state and can also replace the hidden state following rank-one outcomes. [Tezzin, Amaral and Hance, Physical Review A 112, 052208 (2025)](https://arxiv.org/abs/2502.15615)

Sources: [Aaronson, Bouland, Chua and Lowther, prepare-and-measure models](https://arxiv.org/abs/1303.2834), [Leifer, review of the hypotheses of ontology theorems](https://arxiv.org/abs/1409.1570), [Ruebeck, Lillystone and Emerson, §2–3 and Appendix B](https://arxiv.org/html/1812.08218v3), [Ray et al., distinct risk-aware notions of maximality](https://doi.org/10.1103/x382-1cwk).
