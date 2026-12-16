# Detecting the thermal perturbation from nested Ising spin loops

Denis Titov · Independent researcher · [PC-2570](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2570)

**Proposed theorem.** In the square-lattice, zero-field, plus-boundary setting of the card, with the turns around minus corners at four-wall faces, every subsequential law of the full nested spin loops at \(\beta_c+\lambda\delta\), for fixed real \(\lambda\ne0\), is singular with respect to nested \({\rm CLE}_3\) on the same bounded Jordan domain. Here \(\delta=1/n\), \(\beta_c=\frac12\log(1+\sqrt 2)\) and the boundary approximations and topology are as in the card. No uniqueness or existence assertion for a thermal scaling limit is needed.

This is a proposed proof for review. Two parts of the proof are in [grid.md](grid.md) and [pairs.md](pairs.md). [Sources and scope](sources.md) identifies the external inputs. In particular, I use the local and square specific-heat results in Feng's preprint. I do not assume absolute continuity of a complete grid exploration from the theorem on a single chordal interface.

## 1. The strategy

For a smooth compactly supported real test function \(f\), set
\[
 M_\delta(f)=\delta^{15/8}\sum_x f(x)\sigma_x.
\]
Use two nonnegative bumps a small distance apart. The expected product of their masses has a temperature-dependent term linear in the separation times the logarithm of its reciprocal, in scale-invariant units. Summing many such products detects the perturbation. The needed variance estimate concerns *even spin products*, not just FK crossings.

There is a difficulty with applying this observation to loops. Convergence of loop collections need not remember signs of individual lattice spins. Moreover a reconstruction theorem under the critical law alone does not specify the reconstruction under a different law. We use the very same critical estimators at both temperatures. On a sufficiently small square a second moment of the density of the grid record costs a small power of inverse resolution. The critical estimation errors decay fast enough to pay that cost at every finer grid down to the actual spins.

Here are the two results proved in the companion arguments.

* **Grid.** Fix an axis-parallel square \(S\Subset D\) of side \(b\), small enough that \(|\lambda|b\) is below an absolute constant. Use plus conditions on its outside lattice boundary. There are successively finer nested straight grids such that the following holds at both temperatures. Along any joint subsequential limit of the fixed-level explored loop collections and the masses for a countable list of interior \(f\)'s, there are measurable functions \(H_j(f)\) of the level-\(j\) explored loops alone with
\[
 H_j(f)\longrightarrow M(f)\quad\text{almost surely}.
 \tag{1}
\]
The functions are the same for both laws. The indicated joint variables are tight. Only the loops meeting a grid are in the corresponding record. There is no assertion about absolute continuity uniformly in \(j\).
* **Pairs.** In any sufficiently small open square \(V\Subset S\), there is a countable list of pairs of tests supported in \(V\) and a measurable event of their mass products with probabilities one at the critical point and zero at the perturbed point in **any** subsequential limits of the corresponding full-plane masses. The event is universal for those limits. The plane states can be chosen plus. Only even observations occur.

We give the localization argument carefully. In particular, it does not identify a finite-volume magnetization with the full-plane one and does not assume that the limiting thermal loops have the regularity of critical loops.

## 2. Coupling inside a square

The following comparisons are uniform for sufficiently small lattice spacing. Use the FK representation with \(p=1-e^{-2\beta}\), cluster weight two, and the plus color on the wired cluster. Use full-plane plus or the unique state as appropriate. Take \(b\) so small that all distances of a few times \(b/\delta\) under consideration are below the FK characteristic length, also at offset \(2\lambda\delta\). This is possible by the length estimate in [sources.md](sources.md).

Given \(\epsilon>0\), a square \(W\) concentric with \(S\) can be taken so small that, at either temperature, the spins in \(W\) in the original domain, the plus square and the plane can be coupled to agree with probability at least \(1-\epsilon\).

Indeed, take an intermediate square of side \(c\ll b\). For the two finite domains the FK law on its edges is obtained from the plane by conditioning the outside of a region containing the intermediate square with a buffer of order \(b\), with the prescribed wired boundary. One can condition on a finite open exterior wiring of all boundary sites, leaving the interior edges untouched. Equivalently, wire the boundary of the entire finite domain by an exterior circuit and connecting paths. In the Jordan approximations one can also use a circuit in the connected exterior with paths to the fixed boundary. For a formulation independent of any exterior graph convention, condition on everything outside an interior square with side comparable to \(b\), integrate over the induced exterior partitions, and use the plane ratio bound on each realized partition. Such partitions come from disjoint exterior connections and can be realized using a finite exterior edge pattern, with a closed outer cutoff if necessary. The plane FK ratio-mixing estimate (DCM Theorem 1.6(v), see [pairs.md](pairs.md)) bounds total variation on the intermediate square by \(O(c/b)\). In particular the three restrictions can be made equal except with probability \(O(c/b)\).

Inside the intermediate square a dual closed-bond circuit about \(W\) separates all clusters touching \(W\) from the outside except on a set of probability tending to zero as \({\rm side}(W)/c\to0\). Apply near-critical RSW successively in disjoint annuli. Under equality, the clusters inside that circuit can be given the same independent fair colors. First choose \(c/b\) small and then choose \(W\). The same circuit argument with a *primal open* circuit shows that, for a further concentric square \(U\) sufficiently small inside \(W\), except with probability at most \(\epsilon\), no spin wall meeting \(2U\) can leave the concentric half of \(W\). A wall would have to cross a bond whose endpoints have equal color. Use a positive buffer on both sides and separated annuli. All these couplings may be added by disintegration to any pre-existing coupling of the marginal laws.

## 3. Locality of the grid observation

Take \(V\) compactly inside \(U\). For all large fixed levels \(j\), grid cells meeting \(\overline V\) and their immediate neighbors lie in \(U\). In the square limit, off the explored set the integrand for \(H_j(f)\) is the critical one-point function in the remaining component, times the sign \((-1)^{\text{number of enclosing explored loops}}\) and the test function. See (G1) in [grid.md](grid.md).

Suppose two limiting square records at level \(j\) have identical explored loops meeting the open square \(U\). Their explored sets agree there. Thus at almost every point of \(V\) the two remaining components are identical, being confined to a cell by the grid. Loops disjoint from \(U\) contribute only a common sign on \(V\), since a loop disjoint from this connected square encloses all of it or none of it. Only finitely many such loops can enclose it. Consequently the products \(H_j(f)H_j(g)\) agree for all tests supported in \(V\). This argument does not need the same sign from level to level.

Here is a precise way to compare these local records with the **original** loop limits. In both domains use the same underlying lattice. Take grids as in [grid.md](grid.md), choosing the offsets generically also for the two original limit laws. For each of the countably many grid lines, no loop has a coordinate local extremum at its level, almost surely. This follows by Fubini since each continuous parametrized loop has at most countably many values at local extrema, and there are countably many nontrivial loops. For the square records the corresponding regularity follows by fixed-grid absolute continuity. In particular a contact with a line strictly inside the square gives a stable crossing in the sense of attaining both sides. A wall crosses a rounded grid line exactly by using a dual edge across a grid bond.

Couple each original lattice configuration to its respective square as in Section 2. On the good event there, all original and square loops visiting \(2U\) coincide inside the coupled system, including the rule at ambiguous faces, and these loops are contained in the half of \(W\). Carry the good-event indicator in the joint convergence. In a Skorokhod representation with limit indicator one, the equality applies eventually on the lattice. Any nontrivial limiting square-record loop visiting \(U\) is then a limit of complete original loops and is contained inside \(W\). It hits a limiting grid line by compactness. Conversely, any original limiting loop visiting \(U\) comes from such local complete loops. If it hits a grid line, that contact forces the discrete crossing eventually, so the loop also occurs in the square record. This reasoning may be made at each positive diameter cutoff avoiding atoms and then along cutoffs decreasing to zero. It uses local finiteness and the matching topology, and keeps multiplicities. Thus on good events the square records inside \(U\) are fixed by the original loop limit there, for all fixed levels at once.

## 4. Excluding a common part

Suppose a thermal subsequential limit and the critical reference have positive common mass \(a\). Couple the original loop limits to agree with probability at least \(a\), using the common submeasure. The spaces used here are standard Borel, with the usual separable matching representation of locally finite collections of curves modulo reparametrization. One may use countably many finite positive-diameter restrictions off atoms for the subsequence and representation arguments. The critical limit is the critical spin-loop convergence theorem.

Choose \(\epsilon<a/8\) and the squares above. In each temperature separately pass to a joint subsequence of original loops, square records at all fixed levels, the square and plane masses in the pairs lemma, and indicators of successful comparisons. Tightness of the latter masses follows from their second moments. Use a further subsequence wherever necessary, then extend the coupling of original limits by the regular conditional laws of the extra variables. The success indicators cost at most \(4\epsilon\) in total for both temperatures. When they are one, equality between square and plane masses on these tests passes to the limit. Section 3 applies to the joint laws almost surely on the corresponding good events.

With positive probability the original limits therefore agree and both comparisons succeed. On this event all sufficiently fine fixed-level products of the square estimators agree between temperatures. By (1), all countably many plane mass products must agree, contradicting the pairs lemma. Hence \(a=0\). Vanishing common mass is equivalent to mutual singularity and yields the requested measurable separating event in the original loop space, for example by a Hahn decomposition. The choice of small squares depending on the putative overlap serves only to prove zero overlap.

The proof uses neither observability of FK bonds from spin loops nor a passage from singularity of discrete measures to singularity of weak limits. The observables used in the contradiction survive taking the lattice limit **before** the fine-grid limit.
