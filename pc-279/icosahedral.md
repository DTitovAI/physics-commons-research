# Fixed icosahedral directions where five Bob settings beat every fixed-pair CHSH test

Denis Titov · 4 December 2026 · Supplement to the four-setting result for PC-279

The uniform √2 upper bound allows a distinction in experiments with fixed axes. For the centered Alice quartets in the main proof, some pair already gives the entire Bell sensitivity. For the following physically realizable noncentered quartet, a five-column Bell test is strictly stronger than every CHSH test made from the fixed directions, even after Bob optimizes both of his settings.

Put φ=(1+√5)/2. Divide each of (0,1,φ), (0,1,−φ), (1,φ,0), (1,−φ,0) by √(1+φ²) to obtain unit vectors u₁,…,u₄. Define A=√(2−2/√5) and B=√(2+2/√5). The four directions are equiangular as lines. Every fixed-pair CHSH optimum equals (A+B)/2 ≈ 1.376381921. The exact unrestricted-Bob correlation ratio for this same quartet is

    K = [4A+(1+√2)B]/6 ≈ 1.385525722.

Consequently the fixed-quartet Werner threshold is 1/K ≈ 0.721747698, with a visibility interval 1/K < v ≤ 2/(A+B) where this five-setting test detects nonlocality and every fixed-pair CHSH test is local. Both ratios are below √2. Earlier work studies Bell inequalities tied to Platonic solids. This calculation fixes four specified lines of an icosahedron and optimizes over every correlation inequality and every finite set of Bob directions. [Tavakoli and Gisin](https://arxiv.org/abs/2001.00188) · [Pál and Vértesi](https://arxiv.org/abs/2112.03887)

**Attainment.** Take the five integer Bell columns e₂−e₃, e₂+e₄, e₃+e₄, (1,1,1,−1) and (1,−1,−1,1). Over all eight Alice sign classes the largest sum of absolute column scores is 6. Bob measures along each corresponding signed sum of Alice vectors. These sums have lengths A, A, A, A+B and √2 B. The ratio is K. It exceeds the fixed-pair optimum since A/B=1/φ>2−√2.

**Optimality.** Use the 20-ray dual polytope proved in README.md. Its 26 vertex classes give 987 distinct labeled nonzero vertices after signed row permutations. Each ray norm has the form √(k+c/√5) with integer k and c. Pool the rational weights at equal pairs (k,c). Two vertices have the winning combination (1/2)√(2−2/√5)+(1/6)√(4+4/√5)+(1/6)√(4+8/√5), equal to K. Every other vertex is below 1.37706205. The included program enumerates the vertices anew. It bounds 1/√5 by rationals, propagates them through each square root with integer square roots, and checks strict separation from every distinct competitor. Ties are matched symbolically by their coefficient lists. This proves the upper bound for unrestricted Bob directions using only integer and rational arithmetic.

Run `python3 -I icosahedral.py` in the materials directory. It also checks the five integer columns and the strict advantage over all pairs. This supplement concerns the same partial result and its equality cases. Text CC BY 4.0, code Apache-2.0. OpenAI Codex (GPT-6) assisted the research.
