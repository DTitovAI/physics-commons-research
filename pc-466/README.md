# A cross-size timing test for independent electron release in cold photomultipliers

Denis Titov · 4 December 2026 · Partial result for Physics Commons PC-466

At 81 K, H. O. Meyer recorded 30,391 inter-pulse intervals in 857 s and grouped consecutive gaps shorter than 7 ms into bursts. Their average duration rose roughly as the square root of the number of gaps. Meyer proposed an occupancy-dependent trap mechanism. An alternative is a common trigger followed by independent releases. The exponent alone admits that alternative. The combination of durations and end gaps across sizes provides a parameter-free experimental distinction. [2008 measurements](https://arxiv.org/abs/0805.0771) · [Meyer, EPL 89, 58001 (2010)](https://doi.org/10.1209/0295-5075/89/58001) · [Author's original figure](https://meyer1.pages.iu.edu/TAB_4/cold%20emission.pdf)

## A prediction that can be measured without knowing the trigger time

Condition on a packet of n detected electrons. Assume its delays are iid draws from a CDF F conditional on the trap environment, and that the environment has the same distribution at each n. A common time offset may depend on n. Packet membership must be known independently of the measured gaps. Independent thinning is allowed when conditioning on the retained count preserves the delay/environment law. We require finite expected ranges. Define Dₙ as the average first-to-last time, and gₙ,ⱼ as the mean j-th successive gap. Meyer's printed L counts gaps, so n=L+1.

Uniform deletion of one event preserves the smaller sample law. The span shrinks only when an extreme event is removed; ties cause zero change for that endpoint. Therefore

    n (Dₙ − Dₙ₋₁) = gₙ,₁ + gₙ,ₙ₋₁.

For any m≥n and 1≤k<n, a uniform n-element subsample of an m-pulse packet gives

    gₙ,ₖ = Σⱼ C(j,k) C(m−j,n−k) gₘ,ⱼ / C(m,n).

A large-packet gap at position j belongs to the k-th selected gap precisely when k selected indices are among the first j. The complete distribution of the selected relative event times also agrees with that of a separate smaller packet. This gives a trigger-offset-free test with packets drawn from independent runs. Detection dead time must be calibrated and propagated through both samples. For bounded statistics in [0,1], if selection changes the true conditional packet laws by total variation at most εₙ and εₘ, the extra bias in their cross-size comparison is at most εₙ+εₘ by contraction and the triangle inequality.

The first identity implies Dₘ−Dₙ=Σₖ₌ₙ₊₁ᵐ(gₖ,₁+gₖ,ₖ₋₁)/k. Uniformly bounded mean endpoint gaps imply at most logarithmic growth. An exact Dₙ=C√(n−1) would instead require the sum of the two endpoint means to be nC/(√(n−1)+√(n−2)) for every n≥2. The paper discusses initial and final gap scales for illustrative sizes; these are different observables from a series of conditional means for every n.

The square-root exponent is possible for independent release. For example, delays with survival (1+t/τ)⁻² for t≥0 have Dₙ=τ[√π Γ(n+1)/Γ(n+1/2)−1−1/(2n−1)] by integrating the tails of the maximum and the minimum. This grows as τ√(πn). The final mean gap for this distribution is τ√π Γ(n+1)/(2Γ(n+1/2)) for n≥2, so it grows with size. This is an explicit competing release law with a measurable distinguishing prediction.

## Feasible mean durations and a comparison with experimental marks

For a fixed F, write u=F(t). A range crosses t with probability 1−uⁿ−(1−u)ⁿ. The integral over t is Dₙ. The expected k-th gap is the integral of C(n,k)uᵏ(1−u)ⁿ⁻ᵏ. Both formulas also hold after averaging over environments. For a finite maximum size N≥2, every nonzero duration vector is exactly a positive combination of

    Bₙ(u) = [1−uⁿ−(1−u)ⁿ]/[2u(1−u)],   0<u≤1/2,

using at most floor(N/2) terms. Indeed take the measure that integrates 2F(1−F)dt and fold u to min(F,1−F). Its finite mass equals D₂. The kernels are polynomials of degree at most floor(N/2)−1 in z=u(1−u), since sₙ=uⁿ+(1−u)ⁿ satisfies sₙ=sₙ₋₁−z sₙ₋₂. The normalized barycenter has a finite convex representation: if on a supporting hyperplane, the law lies there almost surely and one reduces dimension; in the relative interior it belongs to the convex hull itself. Carathéodory then gives the stated number. Conversely any finite positive combination with weights w is realized by a CDF with the stated ordered plateau levels u and lengths w/[2u(1−u)], with jumps between them. The origin corresponds to constant delays. Classical expected-range characterizations and order-statistic moment theory predate this application. [Papadatos](https://arxiv.org/abs/1610.06835) · [Okolewski and Papadatos](https://arxiv.org/abs/2204.13949)

Figure 5 (left) contains 48 distinct duration markers through L=50. We recovered 44 vertical whiskers whose two endpoints lie strictly inside the plot. Lower/upper endpoints and marker centers in fig5.json are ms readings of the original vector paths. The graph is drawn on a coarse coordinate mesh, about 0.035 ms per vertical step, and the digitized values have been rounded to 0.001 ms. This is graphic precision. The caption does not specify a joint uncertainty level for the bars.

For each cutoff below use all recoverable bars from L=1 up to that cutoff. Expand every vertical interval by the same δ in ms on both sides. The table brackets the **smallest δ** for which an independent-release duration vector fits the enlarged intervals. Arithmetic uses the displayed coordinates as inputs.

| Maximum L | Lower bound, ms | Upper bound, ms | Three gap counts in lower certificate |
| ---: | ---: | ---: | --- |
| 12 | 0.127700 | 0.131292 | 6, 10, 11 |
| 32 | 0.765400 | 0.765403 | 25, 28, 30 |
| 50 | 1.497166 | 1.497379 | 34, 39, 46 |

The lower certificate is distribution free: Dₙ is concave in n by the integral above. For L=6,10,11 the interpolated bound from the two outer lower whiskers is 0.2×3.724+0.8×5.207=4.9104 ms. The upper whisker at L=10 is 4.655 ms. Enlarging both sides by δ requires δ≥0.1277 ms. The other triples work identically. For each upper certificate the positive rational plateau weights in verify.py construct one physical delay CDF that satisfies *every* enlarged interval in that row. This certifies the infimum to a narrow bracket without assuming a parametric fit, a grid-optimality tolerance, a joint confidence level or independent plotting errors.

These discrepancies quantify a property of the published graph under a specified ideal packet model. Gap-threshold burst finding can split one true packet and merge others, dead time can hide fast events, and high-count bins contain few bursts. With uncontrolled packet selection the comparison cannot establish an underlying interaction or reject the microscopic independent-release hypothesis at a stated statistical significance. A direct test would independently mark each packet, retain or explicitly model the acquisition response, randomly subsample the larger packets, and compare the relative-time distributions and endpoint identities against separately observed sizes. This distinguishes failure of count-independent release from the mere presence of a square-root trend. The source of cryogenic electrons and the temperature dependence remain open.

## Reproduction

Run `python3 -I verify.py` using the supplied numerical coordinates. It checks the brackets and subsampling formulas in rational arithmetic. To extract the data independently, fetch Meyer's linked author PDF, install PyMuPDF, then run `python3 digitize.py /path/to/original.pdf` and compare its JSON output with fig5.json. The extractor checks the source SHA-256, uses the printed 0–50 and 0–14 ms scales and removes duplicate overprinted vectors. The right-hand simulation panel is excluded. Data attribution belongs to H. O. Meyer. Analysis text CC BY 4.0, code Apache-2.0. OpenAI Codex (GPT-6) assisted the research.
