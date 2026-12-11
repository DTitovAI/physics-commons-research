# An upper bound of 2√3/27 on the total probability of bunched Bell-pair heralds

Denis Titov · Independent researcher

Four mutually indistinguishable single photons occupy distinct input modes of a fixed passive interferometer. All other inputs are vacuum. Fix the signal outputs and count photons in the remaining modes. A successful branch leaves an exact dual-rail Bell pair, up to the allowed choice of rails and local corrections. A **bunched herald** records two photons in one detector and zero in every other detector.

**Pooled bound.** In one fixed network, the sum of the probabilities of all successful bunched heralds is at most **2√3/27**, for any finite number of vacuum input modes. This is an upper bound from a relaxation. Whether an optical network attains it remains open. At the unrestricted optimum 3/16, at least 3/16 − 2√3/27 of the probability must therefore come from distinct-detector outcomes.

For one specified bunched detector the sharp probability 1/9 and the four equal optimal input intensities 1/6 follow from [Yi Yu, Theorem 3](https://doi.org/10.5281/zenodo.24696359) at n=4. We give an alternative trace–determinant proof below, including the equality condition on unused detector rows. Our pooled estimate starts from Yu’s determinant probability formula for an exact bunched Bell outcome and bounds the sum over the different detectors in the same device. [Yi Yu, §6](https://doi.org/10.5281/zenodo.24764497)

Fldzhyan, Saygin and Kulik constructed a five-mode source attaining 1/9 in 2021. Gubarev subsequently reported numerical evidence for optimality in five modes. The 2023 follow-up on programmable two-qubit sources used numerical optimization for the one-mode frontier. The project separately reports a Lean proof that the optimum **over all patterns together** is 3/16. The two totals describe different events. The 3/16 figure includes separated detector clicks, while our 2√3/27 bound counts only successful events with both photons in one detector. [Five-mode source](https://arxiv.org/abs/2105.06306) · [Gubarev, Sec. 5.2](https://arxiv.org/pdf/2108.09336) · [Programmable sources](https://arxiv.org/html/2204.08788) · [Stanisic et al.](https://arxiv.org/abs/1702.05209) · [OpenRSI result D26](https://openrsi.foundation/openrsi-physics/#D26)

## Reduction to a four-by-four matrix

Let S contain the signal rows on the four occupied columns. Write v for the specified detector row. Rephase the four input columns to make the entries of v real and nonnegative, which changes the input Fock state only by a global phase. Put x=∑vᵢ² and T=∏vᵢ. Form a real symmetric hollow matrix M by setting Mᵢⱼ=vₖvₗ when i,j,k,l are distinct. For the two surviving photons use the convention |ψ⟩=(1/2)∑ Wₐᵦ bₐ†bᵦ†|0⟩, with norm squared tr(W†W)/2. Expanding the four creation operators and normalizing the detected two-photon number state gives W=√2 S M Sᵀ. A Bell pair has precisely four equal nonzero singular values in this representation. Consequently if the branch succeeds and the four singular values of S M Sᵀ are γ, its probability is 4γ². Signal unitaries and permutations of the rails preserve this necessary condition.

The occupied columns are isometric before detection, so S†S ≤ I−vvᵀ. Write S=K S₀ with S₀=(I−vvᵀ)¹ᐟ² and a contraction K. The factorization follows by defining K on the range of S₀ and extending by zero. For x=1 the rank is at most three. If T=0 the determinant of M vanishes and a Bell output is impossible. Hence take x<1 and T>0. For B=S₀ M S₀, the fourth singular value of K B Kᵀ is at most the fourth singular value of B by the singular-value ideal inequality. This includes rectangular S.

## Alternative trace–determinant proof of the single-detector bound

Let J denote the four-by-four all-ones matrix and D=diag(v). Then M=T D⁻¹(J−I)D⁻¹. Congruence gives B one positive and three negative eigenvalues. Two invariants suffice:

    tr(B) = −12T,               |det(B)| = 3(1−x)T².

The trace follows from tr(M)=0 and vᵀMv=12T, and the determinant uses det(J−I)=−3. Set u=6√T. Arithmetic-geometric mean gives x≥2u/3 and 0<u≤3/2. Suppose the smallest singular value of B is at least 1/6. Write the eigenvalues of 6B as a,−b,−c,−d, with all four magnitudes at least one. Then b+c+d=a+2u² and bcd≥b+c+d−2, by expanding the product around one. Since a≥max(1,3−2u²),

    (3−2u)u⁴ ≥ |det(6B)| = abcd ≥ 1+|2u²−2|.

For the final inequality, use a(a+2u²−2), increasing on the stated domain, at its smallest permitted a. For 0≤u<1, (3−2u)u⁴ is strictly increasing up to one on [0,1], while 3−2u²>1. For u>1 the opposite inequality follows from the positive difference

    (2u²−1)−(3−2u)u⁴ = (u−1)[u²(2u+1)(u−1)+u+1].

Thus u=1, and equality in the determinant bound forces x=2/3 and vᵢ²=1/6 for every input. Here B=(2P−I)/6 with P=J/4. All its singular values equal 1/6. This proves γ≤1/6 and p≤1/9. If equality holds after the contraction, K must be an isometry on its four-dimensional input. Indeed the product of the four nonzero singular values of K B Kᵀ equals det(K†K)|det B|, by the polar decomposition of K. Equality forces all four singular values of K to equal one. The identity S†S=I−vvᵀ now leaves no occupied-input amplitude in any other herald row.

For an explicit attainment choose vᵢ=1/√6, c=1/√3 and S₀=I+(c−1)P. The real five-mode unitary with block rows (S₀,−v) and (vᵀ,c) realizes B as above. A fixed passive unitary on the four signal outputs sends the symmetric unitary 2P−I by unitary congruence to the symmetric permutation exchanging rails 1↔3 and 2↔4. An explicit choice is U=E diag(1,i,1,1) Hᵀ, where H is the normalized real Sylvester Hadamard with constant first column and E has columns (e₁+e₃),(e₂+e₄),(e₁−e₃),(e₂−e₄), each divided by √2. The normalized conditional state is (|1₁1₃⟩+|1₂1₄⟩)/√2 up to an overall phase. This fixed output unitary is part of the static circuit.

## Pooling all bunched heralds

For a detector row h (now possibly complex), Yu’s bunched Bell probability formula, with the retained-mode Gram matrix written as S†S, gives the following expression whenever this row heralds an exact Bell pair. [Yi Yu, §6](https://doi.org/10.5281/zenodo.24764497)

    pₕ = 4√3 √det(S†S) ∏ᵢ|hᵢ|.

Indeed the product of the four singular values of S M Sᵀ is det(S†S)|det M|. Let G=I−S†S, the Gram matrix of all herald rows. AM–GM gives ∏ᵢ|hᵢ|≤‖h‖⁴/16; summing over rows gives ∑‖h‖⁴≤tr(G²) since the latter also includes nonnegative squared cross inner products. Therefore the summed probability is bounded by (√3/4)√det(I−G) tr(G²).

For completeness maximize this expression over the four eigenvalues λᵢ∈[0,1]. At a nonzero maximum all positive λᵢ are equal. In fact, for two unequal interior eigenvalues hold (1−λᵢ)(1−λⱼ)=c fixed. With s=2−λᵢ−λⱼ the varying contribution λᵢ²+λⱼ²=(s−1)²+1−2c has no interior maximum as s varies locally in both directions. Eigenvalue one gives zero. With k positive eigenvalues the optimum is at λ=4/(k+4), with factor kλ²(1−λ)^{k/2}. Its square for k=1,2,3,4 is respectively 256/3125, 64/729, 62208/823543 and 1/16. The second value is largest, giving the bound 2√3/27. In particular any source attaining the known 3/16 must obtain at least 3/16−2√3/27 of its total probability from clicks in distinct detector modes.
