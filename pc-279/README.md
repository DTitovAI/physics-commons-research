# Exact four-setting Grothendieck bound with arbitrarily many Bob directions

Denis Titov · 4 December 2026 · Partial result for Physics Commons PC-279

Over all choices of four binary projective directions on Alice's side and arbitrarily many on Bob's side, the largest ratio of an inner-product correlation value to its classical sign bound is **√2** in every real Hilbert space of dimension at least two. The upper bound holds in every dimension. In dimension one the sharp value is 1, since all unit vectors are signs. In particular every such Werner-state experiment has a shared-randomness model for v≤1/√2. Above this threshold a suitable orthogonal pair and CHSH detect a violation. Any correlation witness beating √2 must use at least five settings on each side. We also characterize which four directions can attain equality.

A second result gives the **individual** threshold for a whole family of geometries. For a two-qubit Werner singlet of visibility v, fix four unit Bloch directions on Alice's side. Suppose that, after possible outcome reversals, their vectors sum to zero. Bob may make any projective measurement. In orthogonal axes the four Alice vectors have coordinate signs (+++), (+−−), (−+−), (−−+) and coordinate magnitudes a ≥ b ≥ c ≥ 0, with a²+b²+c²=1. The exact threshold for a shared-randomness model is

**v ≤ 1 / (a + √(b²+c²)).**

For the regular tetrahedron this gives √3/(1+√2). Two of Alice's directions already attain the optimum by CHSH, even when Bob can use the entire sphere. For example, with a=b=c the four measurements cover three-dimensional space, while the maximal violation is attained on a pair. The uniform guarantee for arbitrary Alice measurements in PC-279 remains open.

## The exact finite test for any four fixed Alice directions

Let U have the four vectors as rows. The desired correlation column at Bob's direction w is vUw, up to the global singlet sign. All single-party marginals vanish. Let S consist of the eight sign vectors s=(1,±1,±1,±1). Given nonnegative masses p_s, Alice outputs a shared fair sign times s_i. Choose numbers h_s(w) in [−1,1]. Bob outputs a binary sign with conditional mean equal to that same fair sign times h_s(w). The attainable column is precisely in the zonotope Σ_s p_s[−s,s]. The fair sign can also symmetrize any local model after refining Alice's response into deterministic signs. Thus the representation is necessary and sufficient. Total mass below one is filled with uncorrelated outputs.

By support functions, the optimum total mass K for unit visibility is the minimum of Σ p_s subject to

    Σ_s p_s |r·s| ≥ ‖Uᵀ r‖₂.                                      (1)

Test the following 20 vectors r, identifying r and −r: all 12 vectors e_i±e_j for i<j, and the eight members of S. In fact the eight planes of sign orthogonality cut ℝ⁴ into pointed polyhedral cones (their normals span ℝ⁴). Their full-dimensional chambers have rays at intersections of three independent planes. Taking the signed 3×3 minors of each of the 56 triples gives exactly the stated 20 candidate rays. The included integer enumeration verifies the short list independently of any physical directions. On a chamber the left side is linear, while the norm on the right is subadditive and homogeneous. The ray inequalities therefore suffice for every r. Equivalently, vK ≤ 1 gives a single distribution of Alice signs for every Bob direction.

The dual maximizes Σ_r y_r ‖Uᵀr‖₂ over y_r ≥ 0 with Σ_r y_r|r·s| ≤ 1 for each s. Choose a basic optimum. It uses at most eight positive coefficients, as there are only eight mass columns. For those r with nonzero Uᵀr take Bob's directions along Uᵀr and choose Bell matrix columns y_r r. The dual constraints upper-bound its classical value by one and its quantum value is the dual objective. This constructs a separating experiment when vK>1. The test also applies to correlation rows transformed by a real two-qubit correlation tensor when the marginals vanish. Others have derived setting-count bounds for more general behaviors.

## Uniform four-setting theorem and exact upper certificate

The finite test above also applies in any real Hilbert space: four vectors span a space of dimension at most four. Write G for their 4×4 positive semidefinite Gram matrix, with diagonal entries one. For each vertex y of the dual polytope the quantum objective is Σ yᵣ √(rᵀGr). Every vertex has at most eight positive entries. If its support has size k, at least k independent rows of the eight inequalities Σ yᵣ|r·s|≤1 must be tight; otherwise one can perturb y both ways on that support. Thus selecting every k-element support and every k-element set of tight rows, solving for y and testing the other inequalities exhausts the vertices. Zero gives a trivial bound. The signed permutations of the four Alice rows permute the eight inequalities and 20 coordinates, so only one support from each orbit need be processed. Within that support, its stabilizer identifies equivalent weights.

The standalone verifier computes all 192 signed row permutations modulo global sign. Across k=1,…,8 it checks 1,999 support orbits and solves 28,118 active-set systems with exact integer elimination and rational back substitution. The numbers of nonzero vertex orbits by support size are 2, 4, 3, 5, 2, 4, 4 and 2. These include dominated vertices. The program requires agreement of the complete enumerated set with the 26 archived certificates. The order of the 20 rays and eight sign rows is specified in the code.

For each representative the certificate supplies positive rational hᵣ on its support and a rational diagonal vector d≥0 with

    diag(d) − Σᵣ (yᵣ/hᵣ) r rᵀ ⪰ 0,        (Σᵣ yᵣ hᵣ)(Σᵢ dᵢ) ≤ 2.

Cauchy–Schwarz bounds the square of the objective by (Σ yᵣ hᵣ) times tr[G Σ(yᵣ/hᵣ)rrᵀ]. Positivity and diag G=1 bound the trace by Σ dᵢ. The verifier checks all 15 nonempty principal minors of each 4×4 rational slack matrix, so rounding the search that supplied h and d has no bearing on this proof. The objective is linear in y for fixed G and the dual polytope is compact, since every ray has nonzero dot product with at least one sign. Maximizing over its vertices gives the asserted universal bound. An orthogonal pair reaches it with CHSH, in dimension two already.

For four specified unit directions equality holds **if and only if at least one pair is orthogonal**. Only three orbits in the certificate have bound squared equal to 2. Up to sign changes and permutations they are as follows.

1. Weights 1/2 on e₁+e₂ and e₁−e₂. Equality in Cauchy–Schwarz requires equal norms of u₁+u₂ and u₁−u₂, hence u₁·u₂=0.
2. Weights 1/4 on (++++) and (++−−), with h=(1,1), d=(1,1,1,1). Equality in the trace bound forces u₁=u₂ and u₃=u₄ since the slack is the direct sum of two difference projections. Equality of the two norms then forces u₁·u₃=0.
3. Weights 1/4 on e₁+e₂, e₃+e₄ and (+−+−), with h=(1,1,2), d=(1/2,1/2,1/2,1/2). The trace slack is proportional to the projector onto (1,−1,−1,1), forcing u₁−u₂=u₃−u₄. Equality in the weighted Cauchy–Schwarz bound then gives ‖u₁−u₂‖=‖u₁+u₂‖. Thus u₁·u₂=0.

For arbitrary noncentered quartets whose pairs are all nonorthogonal the test (1) gives the individual threshold. For centered quartets the next argument evaluates it in closed form.

## Solving the centered case

Given centered rows u₁,…,u₄, take X=(u₁+u₂)/2, Y=(u₁+u₃)/2, Z=(u₁+u₄)/2. Then u₁=X+Y+Z and the other rows use the signs displayed above. Equality of the four squared lengths gives X·Y=X·Z=Y·Z=0 by addition and subtraction. Relabeling rows and axes sorts their lengths. The argument includes zero lengths.

Write α=(a,b,c), rᵢ=√(αⱼ²+αₖ²) for cyclic indices, t=b+c−√(b²+c²), and xᵢ=αᵢ−t. Assign mass zero to (++++) and t/2 to each of the four classes with a singleton sign. Give mass xᵢ to the balanced sign vector formed by the i-th coordinate column. All masses are nonnegative since 0≤t≤c.

For e_l+e_m sharing coordinate i, (1) reduces after division by 2 to t+xᵢ≥αᵢ. For e_l−e_m it gives t+xⱼ+xₖ≥rᵢ. For the balanced four-sign normals it reproduces t+xᵢ≥αᵢ after division by 4. For singleton four-sign normals it gives t+Σxᵢ≥‖α‖₂ after division by 2. The all-equal normal has zero right side. The first bound is equality. The second follows because d(s,u)=s+u−√(s²+u²) is nondecreasing in both nonnegative arguments and d(αⱼ,αₖ)≥d(b,c)=t. For the last bound, a+b+c−‖α‖₂=d(b,c)+d(a,√(b²+c²))≥2t since a≥b and √(b²+c²)≥c.

The total mass is 2t+Σxᵢ=a+√(b²+c²). Conversely CHSH on u₁,u₂, with Bob parallel to their sum and difference, gives ratio (‖u₁+u₂‖+‖u₁−u₂‖)/2=a+√(b²+c²). If a sum or difference vanishes the unused direction is arbitrary. This proves sharpness. The homogeneous proof also handles aligned anisotropic Bell-diagonal correlations by using the transformed coordinate lengths and reordering them.

For a noncentered quartet, the unrestricted Bob optimum can exceed the best fixed-pair CHSH test. Four exact icosahedral axes give 1.385525722 against 1.376381921 for any pair. [Five-setting construction and exact optimum](icosahedral.md)

## Reproduction and related work

Run `python3 -I verify.py` for the exact ray enumeration, the separate rational witness calculation and numerical spot checks of the weights on 286 sorted triples. Run `python3 -I four_settings.py` to replay the complete rational upper proof for unrestricted four-row geometries, using vertex_certificates.json and Python’s standard library. In the official PC-279 package run `python3 -I check.py /absolute/path/to/submission`. The 4×3 rational witness attains 1393/985 for its specific four directions. The official checker certifies this example at L1. Its numerical lower bound on the unrestricted Grothendieck constant lies below the published record. The all-directions upper certificate is the analytical proof above and requires mathematical review.

- The reduction for unrestricted Werner states is due to Acín, Gisin and Toner. [Original paper](https://arxiv.org/abs/quant-ph/0606138)
- Avis, Imai and Ito give finite-setting correlation facets including (4,4). [Original paper](https://arxiv.org/abs/quant-ph/0605148)
- Ben Li gives exact quantum violations for the 4×4 correlation scenario. The four-row result here allows arbitrarily many columns. [Original paper](https://arxiv.org/abs/1712.08506)
- Hirsch et al. and Designolle et al. construct global bounds with many settings. [Hirsch et al.](https://arxiv.org/abs/1609.06114) · [Designolle et al.](https://arxiv.org/abs/2302.04721)
- Zambrini Cruzeiro and Gisin bound the number of Bob settings using the common distribution of deterministic responses. [Preprint](https://arxiv.org/abs/2611.37893)
- Márton et al. study stronger record-scale witnesses. [Preprint](https://arxiv.org/abs/2611.22893)

Sebastian Pokutta also reports an unrestricted 301×321 witness above 1.43970. [Author’s archive and certificates](https://lemmata.iol.berlin/grothendieck-lower-bounds/)

The claims offered for review are the four-row unrestricted-column theorem and its equality characterization, the fixed-direction test, and the exact centered-family threshold. The derivation and files were prepared with OpenAI Codex (GPT-6). Text CC BY 4.0. Code Apache-2.0.
