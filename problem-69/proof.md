# Coercivity for sliding square layers in three-dimensional Coulomb jellium

Denis Titov (Independent researcher), 9 December 2026. Written result for Problem 69.

Let each plane of height jh carry the square net a(Z²+sⱼ), with one unit point charge per square. Assume a²h=1 and a uniform neutralizing background. Allow arbitrary real horizontal translations modulo Z², with sⱼ₊ₚ=sⱼ+b for some integer p≥1 and arbitrary fixed twist b. This includes non-Bravais crystals and oblique period cells. Write t=h/a and q=exp(−2πt). The staggered comparison is sⱼ*=j(1/2,1/2). Its energy per charge is E*. Angular brackets below mean a uniform average over one period. Define

    D = ⟨Σᵢ [1−cos(2π(sⱼ₊₁,ᵢ−sⱼ,ᵢ−1/2))]⟩.

**Theorem.** For every t≥5/12, a(E−E*)≥qD/25. At t=1/2 the bound improves to a(E−E*)≥(2q/3)D. Equality of the two crystal energies forces every increment to be (1/2,1/2) modulo Z². Overall common translation is free. These constants are uniform in the period and twist.

At t=1/2 the staggered crystal is exactly unit-density BCC, so the theorem excludes any energy improvement by sliding these planes. For other stated aspect ratios it compares with a body-centred tetragonal Bravais lattice. Its comparison with BCC follows separately from [Muratov and Novaga, Theorem 1](https://arxiv.org/html/2610.29732v1). Their normalization is twice the pair energy per charge used here. The theorem allows arbitrarily large lateral displacements but fixes each layer and its height.

## Coulomb energy difference

Introduce the screened pair potential exp(−μr)/r, μ>0, before taking the neutral limit. Its two-dimensional Fourier transform at nonzero vertical separation z is 2π exp(−|z|√(μ²+|G|²))/√(μ²+|G|²). This follows by Fourier transformation of the screened Poisson equation in the lateral coordinates and solving the resulting line Green equation. Summing over the square net divides by a². The lateral zero mode, same-layer sums, self terms and uniform-background terms are all independent of the translations. Their differences vanish at every μ. For nonzero modes at z=lh the unscreened coefficients dominate absolutely summably in k,l, so dominated convergence applies. The neutral screened limit is the usual periodic Coulomb Green energy with its constant mode removed (in three-dimensional Fourier space the multipliers on nonzero modes converge to 4π/|G|²; the identical point singularity is subtracted). Equivalently one may split its short-distance singularity off first with an Ewald Gaussian. Summing l≥1 counts each pair of planes once. Put r=|k|, zⱼ=exp(2πi k·sⱼ). Then

    a(E−E*) = Σₖ≠₀ (1/r) Σₗ≥₁ (qʳ)ˡ
                [Re ⟨conj(zⱼ) zⱼ₊ₗ⟩ − (−1)^((kₓ+kᵧ)l)].

## One-dimensional spectral inequality

For each k the p-component shift with the twisted endpoint zₚ=exp(2πi k·b)z₀ is unitary. Decomposing z in its orthonormal eigenvectors supplies a probability measure on phases ω, since |zⱼ|=1. Its cosine moments give the real correlations at all l. For 0<u<1 the summed kernel as a function of c=cos ω is

    Fᵤ(c) = (uc−u²)/(1−2uc+u²).

Its derivative is u(1−u²)/(1−2uc+u²)². Hence Fᵤ(c)−Fᵤ(−1)≥A(u)(1+c) and Fᵤ(1)−Fᵤ(c)≤B(u)(1−c), where A(u)=u(1−u)/(1+u)³ and B(u)=u(1+u)/(1−u)³.

Modes with odd kₓ+kᵧ contribute nonnegatively. Keeping just the four unit modes gives 2A(q)D. For an even mode put θᵢ=2π(sⱼ₊₁,ᵢ−sⱼ,ᵢ−1/2). Average over reflections of k=(m,n), which leaves the weight unchanged. Its nearest-plane deficit becomes 1−cos(mθ₁)cos(nθ₂). This is at most m²(1−cos θ₁)+n²(1−cos θ₂). Indeed 1−ab≤(1−a)+(1−b) for a,b≤1 and |sin(mx)|≤|m sin x| for integral m. Exchanging the axes now splits m²+n² equally between the two deficits. We obtain a(E−E*)≥K(t)D with

    K(t) = 2A(q) − (1/2) Σ[nonzero k, even kₓ+kᵧ] |k| B(q^|k|).

Every even nonzero radius is greater than one. Thus K(t)/q increases with t: its positive term 2(1−q)/(1+q)³ increases, and each subtracted term divided by q decreases with t. The exact certificate below gives K(5/12)/q>1/25 and K(1/2)/q>2/3. Positivity and the expression for D prove rigidity.

## Arithmetic and independent checks

[certificate.py](certificate.py) uses rational outward rounding, integer square roots, the alternating arctangent series in Machin's formula for π, and the alternating exponential series with six squarings. It sums the square |k|∞≤10. The omitted square ring of radius n has 8n points, n≤|k|≤√2 n. Its total normalized penalty is bounded by 4√2 (1+q)/(1−q)³ times the sum of n²q^(n−1) over n>10. The ratio of successive summands is at most q(12/11)². The program replaces √2 by 3/2. The exact lower endpoints round down to 0.04800597 and 0.67062214. [ewald_test.py](ewald_test.py) independently checks the normalization using the three-dimensional Ewald formula, two splitting parameters, periodic and twisted examples. Sample tests illustrate the analytic result.

[Bétermin and Petrache](https://arxiv.org/abs/1607.08716) study dimension reduction, prescribed finite sets of layer offsets and Gaussian theta energies. The present estimate treats continuous shifts and the neutral Coulomb energy and measures the cost of slips. [Šamaj and Trizac](https://arxiv.org/abs/1207.3920) treat bilayers. This comparison does not establish literature priority. The unrestricted search allowing deformed nets or independently variable heights remains open. [Official task](https://openrsi.foundation/openrsi-physics/#task-frontier-jellium-bcc)
