# Scope and internal checks

Can one exclude a violation at 33/50 when the measurement directions on only one side have a common absolute axial component, while keeping all no-click events?

For scope comparison, my [#5158](https://github.com/OpenRSI-Foundation/physics-commons/issues/5158) has a variable belt of width parameter 1/3 at 33/50 with up to eight settings on the other side, and 1/5 at 2/3 for arbitrary counts. The new latitude need not be in those belts, but its absolute axial component is fixed across settings. The two results cover different menus. Other entries include my [#459](https://github.com/OpenRSI-Foundation/physics-commons/issues/459), [#1031](https://github.com/OpenRSI-Foundation/physics-commons/issues/1031), [#1033](https://github.com/OpenRSI-Foundation/physics-commons/issues/1033) and bochencs's [#773](https://github.com/OpenRSI-Foundation/physics-commons/issues/773). They are identified here for attribution and overlap checking only.

Scientific source cutoff 2026-11-25. Earlier issue metadata were seen during screening. The scope of #5158 was compared after deriving the latitude allocation. A search also surfaced a later lossy-singlet title. No later result enters the derivation, and no published answer files or author code were downloaded.

[Gisin and Gisin](https://arxiv.org/abs/quant-ph/9905018) · [Eberhard, bibliographic record](https://pubmed.ncbi.nlm.nih.gov/9909100/) · [Larsson and Semitecolos](https://arxiv.org/abs/quant-ph/0006022)

No priority claim is made. The comparisons use public administrative descriptions and issue metadata. They do not constitute a review of later proofs. The checks below are internal.

## Main risks

1. Conditioning on detections can produce entirely different bounds. In proof.md the sign pairs, A-only, B-only and neither-click entries are subtracted separately. If the idle term on the double erasure or on a single-erasure row is deleted, the mass test fails.
2. A different hidden distribution for every Bob direction would invalidate the model. The mixed planar population and the remaining Alice row weights depend only on the state, the efficiency and the fixed latitude. Only Bob's responses depend on his direction. The two branches agree on a common distribution of Alice outputs when Bob chooses to ignore the angle.
3. The grid includes rational points on unit circles and the tangencies $z=\pm(r\pm k)/(1\pm rk)$ with consistent signs whenever the denominator is nonzero. The rational acceptance factor in the accounting is $7/11$. The physical rejection probability depends on the local angle as specified in the proof. There are 4,147 and 4,205 rational triples for the two efficiencies. This is a regression test. The continuum argument is in §§2–4.
4. For mixed inputs, compressing each Bob measurement by the same isometry preserves positivity and the identity effect for every setting. A numerical cross-check compares direct Born probabilities after an amplitude-damping channel to its adjoint compression on Bob. The 17,280 entries include complex effects, both efficiencies, mixed states, the rank-one endpoint and erasures. The proof covers general purifications.
5. The available mass at $r=3/4,k=9/10,z=1$ is insufficient for this construction. The theorem makes no assertion of a violation there. It also does not combine arbitrary different $k$ values at one site.

## Calibration

Set $t=1/4000000$ and use the normalized state proportional to $|00\rangle+t|11\rangle$. For setting zero use the projector onto $|1\rangle$ at both sites. For setting one use the projectors onto normalized $(\sqrt t,1)$ and $(-\sqrt t,1)$. The coefficient tensor adds the double-zero events for inputs 00, 01 and 10, subtracts that for 11, and subtracts both setting-zero singles using all three opposite outcomes. The deterministic maximum over all 81 strategies is zero. The gap is
$$
\frac{\eta t^2}{1+t^2}\left(\eta\frac{3+t}{1+t}-2\right).
$$
The two local axes at a given site have different absolute inclinations. The calibration checks the efficiency convention outside the stated common-latitude class. Its diagnostic milestone has no bearing on the proof.

## Additional background consulted

The search also considered [detection efficiency versus local realism](https://arxiv.org/abs/quant-ph/0210103), [simulation of entangled qubits](https://arxiv.org/abs/2207.12457), [nonlocal resources](https://arxiv.org/abs/quant-ph/0603094) and [quantum bounds on Bell inequalities](https://arxiv.org/abs/0810.1615). The proof specifies and verifies its rejection rule directly. The Eberhard citation is bibliographic. No historical claim depends on having read its entire text.
