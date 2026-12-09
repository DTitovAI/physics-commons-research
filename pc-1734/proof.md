# Optimal error of a stabilizer measurement across a noisy link

Denis Titov (Independent researcher) · Physics Commons PC-1734

## The operation and its cost

Two modules hold the original data qubits on their respective sides of a cut. They can perform arbitrary operations inside each module, communicate classically in both directions, and share an input-independent finite-dimensional resource state \(\omega\). Local work space is free. The data must be returned on their original sides. There is no quantum communication except for what is included in \(\omega\). Equivalently, the link can first distribute a specified collection of states independent of the data. Heralds, when present, are available to both sides.

Let \(S\) be the stabilizer group of the checks to be measured, of binary rank \(s\), excluding \(-I\). Let \(S_A,S_B\) be its subgroups entirely supported on the respective sides, with ranks \(s_A,s_B\). Set \(\chi=s-s_A-s_B\) and \(D=2^\chi\). Write \(P_y\) for the joint projector for syndrome \(y\) and
\[
 {\cal M}(\rho)=\sum_y |y\rangle\langle y|\otimes P_y\rho P_y .
\]
The label can be copied to both sides. Error is half the diamond norm of the difference of the implemented and ideal instruments, so it tests both the label and the returned quantum data, with arbitrary reference entanglement.

Define \(F_D^{\rm loc}(\omega)=\sup_\Lambda\operatorname{Tr}[\Phi_D\Lambda(\omega)]\), with \(\Phi_D\) the normalized maximally entangled state of local dimension \(D\), and \(\Lambda\) any **deterministic**, trace-preserving LOCC protocol. A failed branch must produce an output. Infima and suprema allow arbitrarily close approximation when a protocol optimum is not attained.

**Theorem.** The smallest possible error is exactly
\[
 \epsilon_{\rm cut}(\omega)=1-F_D^{\rm loc}(\omega).
\]
This reduces an arbitrary noisy link to a state-conversion problem. For unrestricted mixed states, evaluating the singlet fraction can itself be difficult. The following cases have explicit solutions.

## Proof

We use two exact conversions. Their ideal ingredients are due to [Chu, Lemma 3.4, Theorem 3.8 and the proof of Proposition 4.2](https://arxiv.org/html/2609.39705v1). We include the arguments to specify the interfaces of the noisy statement.

* From \(\Phi_D\) to \({\cal M}\). Extend bases of \(S_A,S_B\) to a basis of \(S\). Each of the \(\chi\) remaining joint Pauli measurements consumes one Bell pair. For \(P=P_A\otimes P_B\), the two Bell halves control the local Pauli factors; measuring the halves in the \(X\) basis yields an effective Kraus operator proportional to \(I\pm P\), with the sign recovered from the parity of the outcomes. This measures the joint sign without measuring either local factor. Sequentially measuring the commuting checks realizes the stated instrument even when the local factors on one side do not all commute.
* From \({\cal M}\) to \(\Phi_D\). Feed the instrument Bell pairs between each local data input and a local reference. Conditional on \(y\), the output on data and references is the normalized vectorization of \(P_y\). It has exactly \(D\) equal Schmidt coefficients across the module cut. To see this, expand the projector in the Pauli basis and collect terms in cosets of \(S_A S_B\) in \(S\). Each coset gives a product of two local signed Pauli sums. Different cosets give disjoint Pauli supports on both sides. Indeed, if two representatives coincide on one side modulo its local subgroup, their quotient times a local stabilizer acts only on the other side. The two representatives then belong to the same coset. The local sums have the same Hilbert–Schmidt norms in every coset because multiplication by a Pauli is unitary. Vectorization therefore gives a flat Schmidt spectrum of rank \(D\). Local isometries conditioned on the reported \(y\), completed to trace-preserving maps on all inputs, return \(\Phi_D\).

An implementation with diamond error \(\epsilon\), followed by the second conversion, produces a state within trace distance \(\epsilon\) of \(\Phi_D\). Measuring the projector \(\Phi_D\) shows \(1-F_D^{\rm loc}\le\epsilon\). Conversely, locally process \(\omega\) into a state of overlap arbitrarily close to \(F_D^{\rm loc}\). Apply the shared-randomness twirl \(U\otimes\overline U\). The resulting state has trace distance exactly one minus this overlap from \(\Phi_D\), since its orthogonal component has that weight. The first conversion increases this error by at most a factor of one, uniformly over reference and input, by contractivity. This proves equality. When \(\chi=0\) local checks already implement the exact instrument.

## Finite heralded and unheralded noise

1. **Heralded losses.** If the parties know that \(m\) perfect pairs survived, then \(F_D^{\rm loc}=\min(1,2^{m-\chi})\). For \(m<\chi\), Schmidt rank at most \(2^m\) bounds the overlap by \(2^m/D\) on every branch. Embedding the supplied pairs and padding with local product pairs attains it. For \(m\ge\chi\), discard the surplus. For public flags giving a random \(M\), the optimum is the average of the conditional optima: conditioning gives achievability, and linearity gives the converse. Thus
   \[
   \epsilon_{\rm cut}=1-\mathbb E[\min(1,2^{M-\chi})].
   \]
   Arbitrary flag correlations are allowed with this conditional resource model. For four independent link attempts with success probability \(1/2\) and a cut requiring two pairs ideally, the optimum is \(11/64\). In general \(\Pr(M<\chi)/2\le\epsilon_{\rm cut}\le\Pr(M<\chi)\).

2. **Unknown phase errors.** Conditional on \(m\) surviving pairs, their state is a mixture of \((I\otimes Z^z)\Phi_{2^m}(I\otimes Z^z)\) with probabilities \(p_z\). The phase labels are hidden. For any deterministic protocol, let \(f_z\) be the output overlap given \(z\). Then \(0\le f_z\le1\) and \(\sum_z f_z\le2^{m-\chi}\). Indeed, the uniform mixture of all these inputs is \(2^{-m}\sum_x|x,x\rangle\langle x,x|\), a separable state, and every separable output has overlap at most \(1/D\). For \(m\ge\chi\), the sum of the largest \(2^{m-\chi}\) probabilities therefore upper bounds the optimum. For \(m<\chi\), the upper bound \(2^{m-\chi}\max_z p_z\) is attained by correcting the most likely phase and local padding.

   For \(m\ge\chi\), let \(C\) be any binary linear code of length \(m\) and dimension \(\chi\). Local invertible binary basis changes on both sides implement any invertible linear change of phase labels (the inverse transpose action follows from \(z\cdot x\)). Choose the first \(m-\chi\) output labels to be an independent parity-check matrix applied to \(z\). Measuring the corresponding Bell pairs locally in the \(X\) basis reads these labels and discards those pairs. Correct the retained phase using a most likely member of the inferred coset. The overlap attained is \(\sum_{a+C}\max_{z\in a+C}p_z\). This meets the upper bound whenever one can choose the largest \(2^{m-\chi}\) probabilities as a transversal of the cosets. Ties may be broken accordingly.

   For \(\chi=1\) and independent phase flips with probability \(p\le1/2\), the repetition code pairs \(z\) with its complement. The lower-weight choices are exactly a most-probable half, with one choice from each middle-weight pair. The optimal overlap for \(m\ge1\) is \(\Pr(X<m/2)+\tfrac12\Pr(X=m/2)\), \(X\sim{\rm Bin}(m,p)\). With stochastic heralded erasures this expression is averaged over \(M\), using \(1/2\) at \(M=0\).

   A higher-rank example uses the binary Hamming code of length \(m=2^r-1\), \(\chi=m-r\), \(r\ge2\). The zero word and the \(m\) single-bit errors have distinct syndromes since the check columns are the distinct nonzero \(r\)-bit strings. These are the most probable \(m+1=2^{m-\chi}\) patterns for independent flips with \(0\le p\le1/2\). Hence **against every deterministic two-way LOCC protocol**, the exact diamond error is \(1-(1-p)^m-mp(1-p)^{m-1}\). At \(m=7,\chi=4,p=1/10\) this gives \(93559/625000=0.1496944\).

## Relation to the hardware problem

The result applies to any stabilizer cut with the specified \(\chi\). Four disjoint \(Z\otimes Z\) checks crossing the interface, for example, have \(\chi=4\). In a planar layout the entire quantum capacity accessible across the chosen interface must be included. Treating each side as free gives an optimistic cut model. Additional uncounted links, previously prepared entanglement, and extra rounds that generate entanglement change the resource. A threshold theorem for a complete memory also needs faults inside the modules, idle errors, repeated error correction and logical gates. A decoder required to work only on selected noisy code states can have a weaker task than the full instrument quantified here.

The ideal cut invariant, the exact perfect-pair threshold and the known approximate converse belong to [Chu](https://arxiv.org/abs/2609.39705). [Horodecki, Horodecki and Horodecki](https://arxiv.org/abs/quant-ph/9807091) related teleportation fidelity to singlet fraction. [Siddiqui and Wilde](https://arxiv.org/abs/2010.07905) studied noisy bidirectional teleportation in channel distance, and [Fang et al.](https://arxiv.org/abs/1706.06221) studied finite-block entanglement distillation. We apply these principles to both outputs of a stabilizer measurement and give attaining protocols and matching converses for the indicated link models. We make no claim of a new stabilizer invariant, classical code, or solution of the general one-shot distillation problem.
