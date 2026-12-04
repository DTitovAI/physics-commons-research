# Which single external pole repairs the six-point scalar fourfold cut?

Consider one real adjoint scalar circulating in the one-loop six-gluon amplitude. Start with the dimension derivative of Sung's local master and work over formal scalar products with transverse, massless external legs; no four-dimensional Gram relations are used. Sung's obstruction applies to a polynomial assignment, and the paper explicitly leaves a sufficient pole relaxation undetermined. Here an external two-particle pole across the middle label, or alternatively the consecutive three-particle pole, suffices for the scalar cut. The full physical gluon state sum is a separate problem. [Sung, especially §§4–5 and Appendix B.4](https://arxiv.org/abs/2609.10693)

## Two compact completions

For a consecutive triple $i,j,k$, write $a=s_{ij}$, $b=s_{jk}$, $c=s_{ik}$, $S=a+b+c$, $h_{ij}=e_i\cdot e_j$, $v_{ij}=2e_i\cdot k_j$. In the antisymmetrized double-contact seed, either of the following is sufficient:

$$B_c(i,j,k)=-2 h_{ij}v_{ki}/c,\qquad
 B_S(i,j,k)=2[-h_{ij}v_{ki}+h_{ij}v_{kj}+h_{ik}v_{ji}]/S.$$

The added term for each triple is the product of the two intervening inverse propagators, the three spectator emissions, and $[B(i,j,k)-B(k,j,i)]/2$. Each seed is independent of the incoming loop momentum, so the routed reflection makes no additional change to its arguments. Summation over all cyclic triples imposes cyclic and reflection covariance. Word commutators generate tree antisymmetry and Jacobi identities. The product of two inverse propagators vanishes on every maximal and fivefold cut. The placement of each pole refers to the order of its own seed; a relabeled word carries its relabeled denominator.

In the common-denominator convention multiply $B_c$ and $B_S$ by $abcS$. Their polynomials each have just three nonzero monomials. The submitted three-monomial witness uses $B_S$. Independently, \`scalar_cuts.py\` constructs the full ordered three-gluon current and the amputated scalar current by recursion. It sews the six orderings with their routed graph denominators and reduces the difference in the rational function field with five scalar and twelve independent polarization variables. Both seeds make the whole $123|4|5|6$ **scalar** cut vanish after subtraction of the tree answer, including the sector with no polarization contraction. All expressions carry the common three-spectator factor. [Independent calculation](scalar_cuts.py)

## Necessity within the simple-pole seed class

Let $D$ be a nonempty subset of $\{a,b,c,S\}$. For a seed over the common denominator $\prod_{q\in D}q$, allow all nine one-pair tensors multiplied by all homogeneous scalar monomials of degree $|D|-1$ in $(a,b,c,x,y)$. This includes numerators that cancel a listed pole. Exactly those 12 subsets containing $c$ or $S$ admit a completion. The remaining three subsets are $\{a\}$, $\{b\}$ and $\{a,b\}$. In particular allowing both adjacent two-particle poles together still fails. Sufficiency follows by embedding either displayed seed.

For necessity, expand each input monomial after multiplication by the missing common-denominator factors into the cleared generic polynomial cut equation. For the largest failing space $\{a,b\}$ the matrix has rank 23 on 45 raw columns. The certificate gives a rational functional on only 10 output coefficients whose pairing with each of these columns is zero and whose pairing with the physical residual is one. It excludes the two smaller subspaces as well. The ranks for one pole $a,b,c,S$ are respectively $9,9,3,5$ on nine columns each. With all four poles the rank is 81 on 315 columns. The included code checks the normalized dual pairings and returns explicit solutions for all feasible subsets. [Exact witnesses and ranks](pole-classification.json) · [Reproduction code](poles.py)

## The other fourfold scalar topology

To match arbitrary polarizations in two separate two-gluon corners, add the following independent cyclic correction to either completed master. Sum once over unordered *nonadjacent* pairs of gap positions $r,s$ in the cyclic hexagon:

$$\sum_{\{r,s\}}\rho_r\rho_s h_{r,r+1}h_{s,s+1}
                    \prod_{j\notin\{r,r+1,s,s+1\}}\alpha_j.$$

It vanishes on the three-leg-corner cut, since its only two free propagators are adjacent, and it vanishes on all higher cuts. On a two-double-corner cut the only surviving term is the product of the two local contact corrections. The restricted master therefore factors, in each word ordering, into two two-leg blocks $n_{ij}=\alpha_i\alpha_j-\rho_i h_{ij}$ times the untouched singleton emissions. The triple-seed correction vanishes here because the two free propagators are separated.

At a two-leg corner with incoming and outgoing null momenta, the ordered graph operation $n_{ij}/x+(n_{ij}-n_{ji})/s_{ij}$ equals the physical scalar corner $\beta_2$. The script checks this as a polynomial identity after setting the outgoing virtuality to zero. The two disjoint commutators leave the other corner's incoming and outgoing momenta fixed, so the ordered projection factorizes into the tensor product of the two corner operations, including the simultaneous difference term. Their product is the required product of two amputated scalar currents. The two singleton emissions have net positive relative sign. This gives both ordered fourfold scalar topologies and their relabelings, in addition to the maximal and fivefold scalar cuts. The site's checker covers the specified single-pair three-leg-corner equation. The two-corner factorization and unprojected calculation are supplementary. No cut with fewer than four loop edges is asserted.

Denis Titov (DTitovAI), assisted by OpenAI Codex.
