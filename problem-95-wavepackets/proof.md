# Which three-photon measurements survive a wave-packet mismatch?

Denis Titov · 10 December 2026

## Model and result

Each of three dual-rail qubits supplies one photon. Independently of its logical rail, photon k carries an internal state ρₖ (for instance its spectral wave packet). The joint internal state is their tensor product. A finite static passive spatial interferometer acts identically on every internal mode, with any number of additional vacuum ports. Ideal photon counting records the output spatial occupations and sums over internal states. The eight inputs for the discrimination question are equiprobable and form the complete GHZ basis, (|x⟩ ± |x̄⟩)/√2 with x starting in zero. An unambiguous outcome can be discarded or can name one basis element with zero probability of any erroneous identification.

**Theorem 1.** The optimal probability of an unambiguous identification is zero unless all three independent internal density operators are the same pure state. At that exceptional point it is 1/4, using the ideal upper bound recorded by OpenPhysics and the 1998 Pan–Zeilinger analyzer. The zero-probability result below is independent of that ideal upper bound. For pure internal states, the argument applies to every rank-one logical measurement effect. If exactly two photons share a wave packet, such an effect factors across the remaining photon's cut. If all three packets are pairwise nonparallel, every such effect is fully separable.

**Theorem 2.** If two photons share a pure packet and the third has squared overlap s with it, the conditional probability that a named GHZ state is correct, for any event of positive probability, is at most (1+2s)/(2+s). An explicit analyzer has events attaining (1+s)/2. Equality of these two bounds at intermediate s is not claimed.

**Theorem 3.** With three identical pure packets the largest possible GHZ posterior for a two-photons-in-one-port, one-in-another outcome is exactly 3/4. For three photons in one port it is 1/2. Ideal threshold detectors therefore preserve every interferometer's unambiguous GHZ success rate. With uniform independent photon transmission η, vacuum loss, and no dark counts, the optimal unambiguous rate for either detector type is η³/4.

These statements concern the specified receiver and blind detection. Spectrally selective filters, frequency-dependent transformations, resolved arrival times or correlated internal preparations change the measurement model. Approximate discrimination can have high accuracy for nearly matched photons.

## The six paths for an arbitrary output

Order the three output slots of a fixed occupation arbitrarily as o₁,o₂,o₃, including repeated ports. For a pure product of packets φ₁, φ₂, φ₃, the map from the logical input ket to the unobserved internal amplitudes is, up to the common occupation factor,

$$K=\sum_{\pi\in S_3}|\Phi_\pi\rangle t_\pi, 
\Phi_\pi=\bigotimes_{j=1}^3\phi_{\pi(j)}, 
t_\pi(x)=\prod_{j=1}^3 U_{o_j,(\pi(j),x_{\pi(j)})}.$$

Each tπ is a product covector on the three logical qubits. The Born effect is K†K divided by the product of the occupation factorials. This follows by expanding the three input creation operators and summing over an orthonormal basis of internal labels. With repeated output ports the tensor is symmetric under interchange of the corresponding slots. Contracting K with arbitrary formal internal covectors is permitted as a linear-algebra test even for repeated ports. The physical measurement still traces out all three internal slots. [General distinguishability formalism, Shchesnovich](https://arxiv.org/abs/1410.1506)

If an outcome is unambiguous for a particular GHZ vector g, K kills the seven-dimensional orthogonal complement of g. Hence every internal contraction of K is a multiple of ⟨g|, and its effect is either zero or rank one. The same contraction property holds for any positive rank-one effect, with its own supporting vector in place of g. Conversely a nonzero effect proportional to |g⟩⟨g| identifies g. Combining several occupation patterns cannot circumvent this condition because their effects are positive.

## Separating one photon by linear algebra

Suppose packet k is nonparallel to each of the other two. There is a covector f annihilating φₖ and nonzero on both remaining packets. In the annihilator of φₖ, avoiding the other two zeros only requires avoiding the union of two proper linear subspaces. Choose any g₀ nonzero on φₖ. Place g₀ on one output slot and f on each of the other two. Exactly two permutations survive the internal contraction. Both acquire the same nonzero factor. Their sum tπ+tσ factors across the k versus rest cut, because the two terms assign k to the same slot. Therefore if a rank-one effect has support entangled across the k cut, all three of these pair sums vanish, one for each slot. In particular their sum, the matched-packet covector Σπ tπ, vanishes.

If exactly two packets are parallel, choose k to be the remaining photon. For each fixed slot for k the two internal tensors in that pair are identical up to the same overall phase (parallel unit packets can be rephased). Thus vanishing of the three pair sums forces K=0. This proves the claimed cut factorization.

If the packets are pairwise nonparallel, every choice of k is available. A pure three-qubit vector which is not fully separable is entangled across at least two single-qubit cuts. Indeed, separability across two distinct single-qubit cuts makes two one-qubit marginals pure and factors both qubits off. Choose two entangled cuts k,l. On the six permutations draw an edge if the two permutations assign k, or l, to the same slot. Each of the two conditions gives a perfect matching between even and odd permutations. Their union is a connected six-cycle: the two swaps of the other two labels are distinct transpositions and generate S₃. Along every edge the two product covectors sum to zero, so tπ = sgn(π)t_id. The whole K now has only the product logical covector t_id, multiplied by the alternating sum of the internal tensors. Such a map cannot have nonzero rank-one effect with the assumed entangled support. This works also for three different packets lying in a two-dimensional internal space.

## Independent mixed packets

Expand each density operator into pure eigenstates with positive probabilities. Occupation effects are sums of positive effects of these product triples. If their sum is proportional to a GHZ projector, every positive-weight term has support in that same line. For any mismatched triple the preceding argument gives both K=0 and Σπ tπ=0. The latter depends only on the device, the rails and the occupation. It also forces the amplitude of **every** perfectly matched triple to vanish. If the independent input is not three copies of one pure state, its product spectral decomposition contains at least one mismatched triple. This proves the zero branch of Theorem 1. A correlated mixture which always chooses the same pure packet for all photons in a given shot illustrates the importance of independence.

## A quantitative error bound and an attaining control for the lower estimate

Let A,B share φ and let φ_C have squared overlap s with φ. Write it as a sum of a matched component and a component orthogonal to φ. For each possible slot j for photon C, let tⱼ be the sum of the two product covectors with that assignment. Each tⱼ factors across C|AB. In a consistent ket convention, write T for their sum. The occupation effect, up to common normalization, is

$$ E=s|T\rangle\langle T|+(1-s)\sum_{j=1}^3 |t_j\rangle\langle t_j|. $$

The three possible positions of the orthogonal tag are orthogonal even in the ordered-slot description with repeated output ports. For any target GHZ state g, set d=Σⱼ∥tⱼ∥² and a=Σⱼ|⟨g,tⱼ⟩|². Since g has two equal squared Schmidt coefficients across C|AB, a≤d/2. Cauchy–Schwarz gives |⟨g,T⟩|²≤3a. Thus the weight of g in E is at most (1+2s)d/2, and the weight of the seven wrong states is at least (1−s)(d−a)≥(1−s)d/2. Their ratio proves Theorem 2 for any outcome and for sums of outcomes. When d=0 the outcome has zero probability.

For an explicit control route rail 0 of qubit j to arm j and rail 1 to arm j+1 cyclically. Within each arm mix the two rails on a balanced beamsplitter. A computational word gives one count per arm precisely when all its bits agree. The two all-equal words differ by a cyclic permutation of the internal packets at these counts. With A,B identical the overlap of these two internal tensors is s. For each of the eight one-per-arm patterns, the two possible GHZ input likelihoods are (1+s)/8 and (1−s)/8 in one order or the other. The conditional confidence is (1+s)/2. For s=1 the two GHZ inputs are identified on every trial in which they occur, giving 2/8 under the equal prior. [Pan and Zeilinger](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.57.2208) · [Registered ideal upper bound, Problem 95](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-ghz3-measurement)

## How much information can a collision carry?

For identical packets a triple in one port induces a product logical covector. Its squared overlap with any GHZ vector is at most half its squared norm; a row supported on the three zero rails attains this value. For a (u,u,v) outcome choose |0⟩ locally along the entries of output row u on each qubit (in the ket convention). Expanding the permanent places the normalized outcome vector in the span of |000⟩,|100⟩,|010⟩,|001⟩. Zero local row restrictions are handled by continuity or by directly factoring the remaining product term. In these local bases the projector onto the span is (I+Maj)/2, where Maj=(Z₁+Z₂+Z₃−Z₁Z₂Z₃)/2. A GHZ vector has zero expectation of every one-qubit Pauli observable, and |⟨Z₁Z₂Z₃⟩|≤1. Hence the projection has squared norm at most 3/4. The bound agrees with the GHZ witness for the W class. [Acín et al.](https://arxiv.org/abs/quant-ph/0103025)

The two real rows proportional to (1,1,1,1,1,1) and (1,−1,1,−1,1,−1) are orthogonal and can be completed to a unitary. The (u,u,v) vector is proportional to the sum of |−++⟩, |+−+⟩ and |++−⟩; its squared overlap with GHZ-minus is 3/4. Since no collision identifies a GHZ state, all unambiguous outcomes have three distinct clicks. With exactly three input photons, each such threshold record specifies its full occupation. For uniform loss, move the loss channels to the inputs by covariance under the passive spatial transformation. Once any photon has been lost, the two complementary GHZ branches leave orthogonal records in the environment and the sign is inaccessible. Only the probability η³ of full survival can contribute, and the cyclic control attains the ideal success on this sector. This proves Theorem 3.

## Verification and scope

The verifier expands creation operators in a spatial × internal basis using rational probabilities, retaining output multiplicity factors, then traces the internal labels and normalizes every one of the eight input laws. Controls cover identical, partially overlapping, orthogonal, mixed and distinct coplanar wave packets and the sharp collision example. The proof supplies the universal quantifiers. A second implementation compares the permutation-Gram expression with an internal-label Fock expansion through a dense rational six-mode orthogonal device. All 1,792 probabilities agree exactly. The permutation Gram ranks in the four controls are 1, 3, 5 and 6. [Independent algorithm](crosscheck.py)

These calculations do not re-run the project's Lean comparator for identical photons. Work on partially distinguishable fusion and four-body GHZ measurements supplies further context. The present claims concern a complete three-qubit basis, receiver-blind independent internal states, and exact zero-error outcomes. [Fusion and partial distinguishability](https://arxiv.org/abs/2609.01019) · [Photonic GHZ measurements](https://arxiv.org/abs/2610.41524) · [Exact controls](verify.py)
