# Exact six-photon GHZ heralding requires identical independent wave packets

Denis Titov · 11 December 2026

## The source model

Inject six single photons into six orthogonal spatial input modes. Each photon has an independent internal density operator, covering spectral, temporal or other unresolved degrees of freedom. The joint internal state is their tensor product. A fixed passive interferometer acts on space by \(U\) and as the identity internally. Other inputs are vacuum. A herald resolves spatial occupations, sums over internal states, and leaves three photons in six signal rails. Success requires one photon per rail pair and a pure three-qubit GHZ state after known local corrections. Leakage counts against the fidelity. Only the detected photons may be measured. In particular, a destructive check of the three signal photons is outside this definition. The arguments apply separately to each recorded pattern.

**Result.** An exact GHZ state can be heralded with positive probability in this class if and only if all six internal density operators are the same pure state. In the affirmative case the standard balanced circuit succeeds with probability \(1/32\). For five identical pure packets and one odd pure packet, write \(s\) for their squared overlap. At every nonzero herald of every circuit in the class the conditional GHZ fidelity obeys

\[
 F_h\ \le\ 1-\frac{1-s}{4(1+5s)}.
\]

For matched pure packets the twelve-mode example achieves an exact total yield of 1/32. The present proof gives zero exact yield for every other independent preparation. For the matched case, 1/32 is also the optimum **if** the upper bound reported by OpenPhysics for the fixed-pairing, ideal-input n=3 case of Problem 97 covers all circuits allowed here. This requires coverage of the permitted numbers of spatial modes, the fixed signal rail pairs, all accepted full count patterns, and the local corrections permitted for each herald. We use the reported upper bound only for this conditional statement. The distinguishability criterion, the fidelity bounds, and the achieved 1/32 rely on the arguments and example below. The original Problem 68 construction target is 1/16. [Problem 68](https://openrsi.foundation/openrsi-physics/#task-frontier-ghz6-heralded) · [Reported ideal bound for Problem 97](https://openrsi.foundation/openrsi-physics/#D42) · [Varnava, Browne and Rudolph](https://doi.org/10.1103/PhysRevLett.100.060502) · [Singh et al.](https://arxiv.org/abs/2602.09495)

## Why six inputs force the signal rails to separate into packet classes

First take pure packets \(\phi_i\). Project the \(i\)th spatial input column of \(U\) onto the signal rails and call it \(w_i\). After conditioning on a detector pattern, the signal's one-particle density matrix is supported in
\[
 V=\operatorname{span}\{w_i\otimes\phi_i:1\le i\le6\}.
\]
Indeed, expand the six transformed creation operators into signal and detector parts. All surviving creation operators belong to \(V\), also after taking mixtures over detector labels.

For a successful event the one-photon-per-pair sector is a tensor product over the three pairs of logical qubit and internal space. Purity of the logical marginal implies that the logical GHZ projector factors from the joint internal state. Each logical qubit has marginal \(I_2/2\). Different pairs have zero off-diagonal entries in the one-particle density matrix because the occupation in each pair is fixed. The one-particle matrix, normalized to trace three, therefore has blocks \((I_2/2)\otimes\rho_j\), with \(\rho_j\) the internal marginal at pair \(j\). Its rank is \(2\sum_j\operatorname{rank}\rho_j\), at least six. Since \(\dim V\le6\), equality holds. Every \(\rho_j\) is a pure ray \(\chi_j\), all six signal columns are linearly independent, and
\[
 V=\bigoplus_{j=1}^3(\mathbb C^2_j\otimes\chi_j).
\]
The component of \(w_i\) at pair \(j\) must vanish unless \(\phi_i\) and \(\chi_j\) are parallel. In particular at most three distinct input rays are possible, and a class covering \(a\) pairs has exactly \(2a\) inputs. The latter assertion follows by counting the independent columns spanning each direct summand.

## Two different rays

Apply the same invertible linear map on the span of the two internal rays at every photon, chosen to make the rays orthogonal. This is an algebraic change of vectors. It commutes with the spatial interferometer and with the detector occupation projection. The pre-trace joint postselected vector stays nonzero. Internal filtering on the signal and detector slots preserves the factored pure logical GHZ. Overall normalization is immaterial. These statements can be seen before discarding the hidden labels by keeping all detector slots as output tensors.

With orthogonal tags the two species start in a product and evolve independently. Further resolving the tag at each counted port leaves a product between the two species. At least one such refinement has positive probability, and every nonzero refinement must give the same pure logical signal. Each rail pair receives only its own class by the rank argument. The product therefore separates the two nonempty groups of pairs. GHZ has Schmidt rank two across this cut, a contradiction.

## Three rays, including rays in a two-dimensional internal space

Each of the three pairs has two source photons of its own ray. Project the signal to one photon per pair. This projection acts identically on any successful state. Exactly one photon from each of the three groups must then reach an ordered detector slot. The signal packet at each pair is already fixed. Keeping the detector labels explicit gives, up to a common occupation normalization,
\[
 K=\sum_{\pi\in S_3}
   \bigotimes_{\ell=1}^3\phi_{\pi(\ell)}
    \ \otimes\ t_\pi .
\]
Here \(t_\pi\) is a product of three logical vectors. Its factor for group \(j\) is the sum of the two ways to keep one of its two inputs at signal pair \(j\) and send the other to the assigned detector slot. It depends only on that slot and that group. Ordered slots are permitted even if a spatial detector is repeated. The physical joint tensor then has the corresponding permutation symmetry. This expansion is the creation-operator form of the standard distinguishability formalism. [Shchesnovich](https://arxiv.org/abs/1410.1506)

Every contraction of the hidden tensor of an exactly heralded state must be proportional to the same logical GHZ vector. For any group \(j\) there exists a covector \(f\) that kills \(\phi_j\) and is nonzero on the other two rays. In the annihilator of \(\phi_j\), the other two vanishing conditions are proper hyperplanes and their union cannot cover the space. Put \(f\) on two detector slots and a covector nonzero on \(\phi_j\) on the remaining slot. Exactly two terms survive with the same scalar prefactor. Their sum factors across \(j\) because the logical vector for \(j\) is the same. Since GHZ is entangled across \(j\), that sum must be zero.

For two different choices of \(j\), the corresponding pairings of the six permutations form a connected six-cycle. Indeed, holding the slot for one label fixed exchanges the other two labels, and two distinct transpositions generate \(S_3\). Consecutive logical vectors sum to zero along that cycle. Thus \(t_\pi=\operatorname{sgn}(\pi)t_{\rm id}\). Now \(K\) has at most the one product logical direction \(t_{\rm id}\), inconsistent with nonzero GHZ. This cancellation is the part transferred from the measurement argument in [earlier issue 473](https://github.com/OpenRSI-Foundation/physics-commons/issues/473). The six-column rigidity is needed here because the signal is generated and retained.

## Mixed inputs

Decompose the independent input density operators spectrally. The heralded logical positive operators sum with positive weights. If the sum gives a pure GHZ with no leakage, every nonzero term does too. A mismatched pure tuple must consequently give zero probability for the entire herald. Apply the identical rank-one internal map \(|a\rangle\langle f|\) to all six photons, choosing \(f\) nonzero on every ray in that tuple. It commutes with the spatial projection and maps the zero postselected vector to zero. Before the interferometer it turns all six packets into \(a\) with a nonzero scalar prefactor. Thus every fully matched tuple also has zero probability for this same event. Independence supplies at least one mismatched positive-weight tuple unless all six operators are the same pure state. The argument uses only each finite tuple of populated eigenvectors and includes trace-class input states. Correlated preparations and internally resolving devices have different hypotheses.

## Sharp fidelity when even one mode is missing

For three identical photons in six rails, the maximum squared overlap with GHZ among states whose one-particle support has dimension at most five is exactly \(3/4\). This geometric statement allows arbitrary three-boson states on the available five modes. To see it, choose a missing unit mode \(z\). The best squared overlap is exactly the GHZ probability that \(z\) is empty: project the target onto this vacuum sector and normalize. Local rotations can be absorbed into the choice of \(z\).

Put \(x_j=|z_{j,0}|^2,\ y_j=|z_{j,1}|^2,\ a=\sum x_j,\ b=\sum y_j,\ a+b=1\). Let \(X=x_1x_2x_3,\ Y=y_1y_2y_3\), and let \(e_2\) denote the sum of the three pair products. For occupation \(N_z\le3\), the vacuum projection is \(1-N_z+{N_z\choose2}-{N_z\choose3}\). Annihilating one, two or three photons of the target in mode \(z\) gives
\[
 \Pr_{\rm GHZ}(N_z=0)
 =\tfrac12+e_2(x)+e_2(y)
       -3|z_{1,0}z_{2,0}z_{3,0}+z_{1,1}z_{2,1}z_{3,1}|^2.
\]
The relative phase can only increase the right-hand side up to the value with subtraction \(3(\sqrt X-\sqrt Y)^2\). Schur's cubic inequality \(a^3+9X\ge4a e_2(x)\) implies \(e_2(x)-3X/a\le a^2/4\); likewise for \(y\). For clarity, Schur follows by ordering the three entries \(u\ge v\ge w\) and writing its left side minus its right side as \((u-v)^2(u+v-w)+w(u-w)(v-w)\). For \(ab>0\), using \(X\le a^3/27,\ Y\le b^3/27\) bounds the excess over \(1/2\) by
\[
 \frac{a^2+b^2}{4}
     +3\big[(b/a)X+(a/b)Y+2\sqrt{XY}\big]
 \ \le\ \frac{a^2+b^2}{4}+\frac{ab}{9}(1+2\sqrt{ab})
 \ \le\ \frac14 .
\]
Continuity gives the endpoint cases. Equality is attained by taking \(z=(|1,0\rangle+|2,0\rangle)/\sqrt2\), so \(x=(1/2,1/2,0),\ y=0\). This establishes a sharp bound on the five-mode subspace. Physical heralds need not realize its projected optimizer.

## A quantitative bound with one odd photon

For a fixed herald, denote its probabilities for a matched and a completely orthogonal sixth photon by \(p_m,p_d\). The general pure packet decomposes as \(\sqrt{s}\phi+\sqrt{1-s}\phi_\perp\) after a phase choice. The total tag-number sectors are orthogonal. Both the success probability and the GHZ numerator (with the identity on internal labels) are the corresponding convex sums. Erasing the sole orthogonal tag maps the five-plus-one tensor sector to six identical bosons by \(\sqrt6\) times the symmetric projection in the six ordered spatial particle slots. This can also be verified on normalized Fock basis tuples, where merging into a spatial mode with \(k\) ordinary photons multiplies by \(\sqrt{k+1}\). Erasure commutes with a fixed spatial occupation event, hence \(p_m\le6p_d\).

In the orthogonal-tag experiment refine the detector record by species. If the odd photon was detected, the three surviving photons have the same internal packet and at most five populated one-particle directions in six signal modes. The preceding geometric bound gives fidelity at most \(3/4\).

If the odd photon survives, its signal state factors from the two ordinary photons at fixed refined counts. In the correct occupancy sector, the identity of its qubit is an orthogonal hidden record. For a given qubit \(j\), project the odd photon into that pair and the two ordinary photons into the remaining pairs, one each. The resulting logical state factors across the cut \(j\). Its GHZ weight is at most half its probability, by the two equal Schmidt coefficients. Summing over \(j\) bounds the GHZ weight by half the total probability. Combining both cases yields unconditional error weight at least \(p_d/4\) on the tagged branch. For \(s<1\) and a nonzero herald,
\[
 1-F_h\ \ge\ \frac{(1-s)p_d}{4\,[s p_m+(1-s)p_d]}
 \ \ge\ \frac{1-s}{4(1+5s)} .
\]
Local corrections or combining records with their own corrections preserve the bound. Sharpness of this quantitative ceiling is open.

## The balanced circuit with one odd photon

At each of three sites put two photons through a balanced beamsplitter, then tap each resulting rail with intensity \(1/2\). Keep the six untapped rails. Interfere the tap of rail 0 at site \(j\) with the tap of rail 1 at site \(j-1\), cyclically, on another balanced beamsplitter. Accept one count per last beamsplitter, with either sign output. Matched photons at a site bunch into a two-rail NOON state. For the three successful counts, each site must contribute once because both its photons can reach only one final beamsplitter in either NOON branch. All three choices of branch must agree. The signal then has the two GHZ alternatives with equal magnitude and a known sign. This gives eight heralds of probability \(1/256\) and total \(1/32\), consistent with the known ideal source. [Varnava et al.](https://doi.org/10.1103/PhysRevLett.100.060502) · [Chin, Ryu and Kim](https://doi.org/10.1103/PhysRevLett.133.253601)

Christopher Sparrow computed the matched and one-distinguishable-photon sectors of this balanced GHZ generator. Equation (6.23) gives total herald probability \(1/32\) for matched photons. With one orthogonal photon it gives \(3/64\), including \(2/64\) in the logical subspace. Equations (6.24)–(6.25) give the target weight within that logical subspace as \(3/24+3/12=3/8\), hence the joint probability of a herald and its corrected target is \((2/64)(3/8)=3/256\). [Sparrow, PhD thesis, §6.6.2, Eqs. (6.23)–(6.25)](https://doi.org/10.25560/67638)

The curve below is the exact one-odd-photon specialization of Sparrow's sector calculation. With five matched packets and one packet of squared overlap \(s\), there can be at most one orthogonal tag. After tracing internal labels, the herald probability and joint target weight are the sums of their two sector values with weights \(s\) and \(1-s\). This identity holds over the whole interval \(0\le s\le1\). The accompanying integer Fock calculation reproduces the two sector values for every position of the odd photon. Summing over the eight heralds gives
\[
 p_h=\frac{3-s}{64},\qquad p_hF_h=\frac{3+5s}{256},\qquad
 F_h=\frac{3+5s}{4(3-s)} .
\]
At \(s=9/10\) the herald probability rises from \(1/32\) to \(21/640\) while the fidelity falls to \(25/28\). An independent permanent expansion verifies all 14,560 signed amplitudes tested, including zero amplitudes. [Exact calculation](verify.py)

The official ideal-input program verified all eight heralds of the submitted control and returned L2, score 0, with exact success \(1/32\). The five-mode theorem also has 1,456 exact checks comparing projected permanents with the vacuum formula, including saturation. Lean checks the ordered cubic inequality, its final five-mode envelope step, and normalization of the one-odd-photon error bound. The universal optical claims require reading the proof. [Official output](check_output.txt) · [Sharpness check](missing_mode.py) · [Lean lemmas](Fidelity.lean)
