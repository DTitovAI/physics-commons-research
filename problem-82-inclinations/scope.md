# Scope, checks and attribution

## Scope of the result

The [problem](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) asks for a strict Bell violation at $33/50$ for at most eight binary settings on each qubit under independent loss. The [official package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-eberhard-qubit) was checked against revision ce61e4ef622235391184986546e54901dceabe45. The proof concerns the impossibility of such a violation under explicit restrictions. A local model is sufficient because for any finite list of inputs one can sample any local coins for every input in advance. The distribution then lies in the convex hull of deterministic local assignments. Its value on any Bell functional is at most the deterministic maximum.

The first result applies to arbitrary states in the specified belts. The second applies to one fixed state and two restricted menus of directions. Neither implies the unrestricted answer. The endpoints are sufficient. No optimality or priority over all literature is claimed.

## Comparison with earlier contributions

These links identify the earlier claims and the development of this work. References to earlier submissions serve attribution and comparison. All mathematical arguments needed here are given in this package.

- [Denis Titov, #5158](https://github.com/OpenRSI-Foundation/physics-commons/issues/5158) and its [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/f88ae3e08c2e87a09eed58abf0782fd24e53a0c1/problem-82-equatorial-belt/proof.md) treated a variable one-sided belt to $1/3$ at $33/50$ with at most eight opposite settings, and to $1/5$ at $2/3$. Here the endpoints increase to $57/100$ and $53/100$. Both menus may now be continuous. The separate low-bias result in that submission is outside the comparison.
- [Denis Titov, #5215](https://github.com/OpenRSI-Foundation/physics-commons/issues/5215) and its [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/372dbb778d7ffaf2542055c3637430ef9c0587ee/problem-82-latitude/proof.md) have a single common absolute axial component, up to $1411/1889$ and $5/7$, respectively. Those single-latitude endpoints remain larger. The present argument makes the polar and azimuthal responses compatible for **different** inclinations at once. For example Alice can use 0 and $1/2$ on the same run of the protocol as alternative inputs.
- [Denis Titov, #1033](https://github.com/OpenRSI-Foundation/physics-commons/issues/1033) and its [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/e12ef0be16836bd6faa376258509a8f9b46f42a0/problem-82-continuum/proof.md) used a shared pair of thresholds for a squared distance on Schmidt cones. Here that device treats exactly vanishing joint entries while an exact submeasure deals with the simultaneous presence of poles, equators and intermediate inclinations.
- Other comparisons include [#459](https://github.com/OpenRSI-Foundation/physics-commons/issues/459) on paired settings and [#1031](https://github.com/OpenRSI-Foundation/physics-commons/issues/1031) on small Schmidt cones. [bochencs, #773](https://github.com/OpenRSI-Foundation/physics-commons/issues/773) describes exclusions based on the largest Schmidt weight and fixed meridian planes. The new belts allow all Schmidt weights and unrestricted azimuths. The eight centers of Theorem 2 span three dimensions, and the larger Schmidt weight there is $4/5$. Only problem and submission descriptions were used to compare other authors' coverage.

## Scientific background and date disclosure

- [Eberhard, Phys. Rev. A 47, R747 (1993), bibliographic entry](https://pubmed.ncbi.nlm.nih.gov/9909100/) is the historical reference named by the task. The problem sets the comparison value $2/3$.
- [Larsson and Semitecolos, quant-ph/0006022](https://arxiv.org/abs/quant-ph/0006022) discuss their family of Clauser–Horne tests. [Massar and Pironio, quant-ph/0210103](https://arxiv.org/abs/quant-ph/0210103) discuss local models giving efficiency bounds. These abstracts provide context. No bound from them is assumed in the argument.
- [Gisin and Gisin, quant-ph/9905018](https://arxiv.org/abs/quant-ph/9905018) describe singlet simulation by local selection. The response functions and all marginal bounds used here are derived directly.
- Other abstracts screened for scope included [finite shared randomness](https://arxiv.org/abs/1412.1416), [limited detection efficiency](https://arxiv.org/abs/1507.04937), [no-signaling bounds](https://arxiv.org/abs/1607.04350) and [noisy measurement compatibility](https://arxiv.org/abs/2309.12290). No theorem from these papers is used.
- The scientific literature cutoff in the task is 2026-11-25. A later December lossy-singlet result surfaced in search snippets even with date filters. No claim, number or argument from it was used. This is a continuation of the contributor's own work. The earlier in-house proofs listed above were consulted and their pinned submissions, which postdate the cutoff, were compared for attribution and overlap. This is not a blind, cutoff-isolated attempt. The proofs here are self-contained. Please assess scope and cutoff compliance on that basis. No published record data, answer-bearing ancillary files or other authors' implementation code were downloaded for the solution.

## Independent checks within this submission

For the two principal belts the hand estimates in [analytic.md](analytic.md) avoid reliance on the grid proof. In the latter, all intervals have exact rational or outward-rounded integer endpoints. The numerical diagnostic integrates across response discontinuities and evaluates amplitudes directly. Float sampling does not prove the result. The two central decompositions are checked by sums of positive integers, independently of the optimization code.

For a failed preliminary layer bound take $c=3/10$, $t=3/5$, $z=(c+t)/(1+ct)$. With $R=1$ the required transfer exceeds the available capacity by $h-(1-z)/2=133/1180$. Treating the two sign probabilities independently misses this. The final bound in (3) and the pooled lower interval in §5 cure separate issues. No claim is made for the entire belt $[0,.60]$.

## Checker control on exactly the eight centers

The checker expects a single Bell tensor. [calibration.py](calibration.py) builds one for the state and all eight centers of Theorem 2. Assign $+1,-1,+1$ to the two signs and failure for the purposes of the functional only. The quantum and local tables retain all three outcomes. For zero-based label quadruples $(p,q,r,t)$ take
$$
 E_{pr}+E_{pt}+E_{qr}-E_{qt}
$$
and its transpose for each of $(0,1,3,5),(0,2,4,6),(0,1,7,5)$. Each term of four correlations is bounded by two locally, and all positive answers attain the sum 12. At efficiency one the quantum value is $382/25$. The sum of the two one-click coefficients is $312/25$, and with both arms erased the value is 12. The gap is
$$
 \eta^2(382/25)+\eta(1-\eta)(312/25)+(1-\eta)^2\,12-12
 =\eta(370\eta-288)/25 .
$$
At the target the exact gap is $-7227/6250$. The [checker output](check_output.txt) is valid, milestone L1, score 0. Its level field is internal to the checker. No grade or proof validation is inferred. This control tests the conventions on the actual directions. Theorems 1 and 2 concern **every** functional for their respective menus and require mathematical review.
