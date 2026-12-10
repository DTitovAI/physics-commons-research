# A sharp one-mode fidelity threshold for photonic GHZ states of every size

Denis Titov · Independent researcher · 11 December 2026

For $n\ge2$, put one rail pair at each of $n$ sites and write $G=(|0^n\rangle+|1^n\rangle)/\sqrt{2}$ in dual-rail encoding. Fidelity here is $\langle G|\rho|G\rangle$, with the full $n$-photon state normalized **before** discarding any wrong pair occupations. Local rail rotations are allowed. Three statements follow.

1. Among all states of $n$ identical photons on the $2n$ rails whose one-particle support misses a spatial mode, the maximal fidelity with $G$ is **exactly $3/4$**. The maximizing state exists at every $n$. The assertion includes arbitrary mixed bosonic states with the support restriction.
2. If the fidelity of a state on the rails is $F>3/4$, the mean occupation in **each** unit mode is at least $(\sqrt F-\sqrt{3(1-F)})^2/4$.
3. In the static passive setup of Problem 97, let $2n-1$ independent input photons have the same pure internal packet $\phi$. Let the remaining photon be independent with arbitrary internal density operator $\sigma$, and write $s=\langle\phi|\sigma|\phi\rangle$. At any positive-probability herald, after its local correction,

$$
 F_h\le 1-\frac{1-s}{4[1+(2n-1)s]} .
$$

Thus for this one-imperfect-input family the optimum **probability of an exactly pure GHZ** is zero for $s<1$, and equals the fully matched optimum at $s=1$. OpenPhysics reports $2/4^n$ for the latter in discovery D42. The geometric constant $3/4$ is sharp. Optimality of the full interpolation as a function of $s$ for physical circuits is open. Previous work of this contributor treated three signal photons. The all-size estimate requires a different bound on a bosonic vacuum probability. [Problem 97](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-ghzn-generation) · [OpenPhysics D42](https://openrsi.foundation/openrsi-physics/#D42) · [Earlier three-photon result](https://github.com/OpenRSI-Foundation/physics-commons/issues/477)

## Vacuum probability in a single Fock branch

Put one photon in each of $n$ mutually orthogonal modes. For a normalized test mode $z$, let $x_i=|\langle z,e_i\rangle|^2$ and $a=\sum_i x_i\le1$. Unoccupied orthogonal modes may carry the rest of $z$. The probability that the test mode is empty is

$$
 V(x)=\sum_{j=0}^{n}(-1)^j j!\,e_j(x)\ \le\ \frac{1}{1+a},
$$

where $e_j$ is the elementary symmetric polynomial and $e_0=1$. The identity follows by projecting every one-particle factor with $I-|z\rangle\langle z|$. The bosonic overlap is the permanent of the one-particle overlap matrix. In its expansion, choosing the rank-one term on a subset of $j$ indices contributes $(-1)^j j!$ times the product of their $x_i$. Equivalently, use the factorial moments of the number in $z$.

To prove the inequality fix $a>0$ and maximize $V$ on the simplex. Choose a maximizer with the smallest possible number of nonzero entries. Holding the sum of two positive entries and the other entries fixed, this symmetric multiaffine polynomial is affine in the product of the selected entries. If those entries differ, their product is interior to its feasible interval. An interior maximum forces the affine function to be constant, so one can move one entry to zero without lowering the value. This contradicts minimal support. Thus it suffices to treat $k$ equal positive entries $a/k$.

Integrating monomials against $e^{-t}$ gives

$$
 V_k(a)=\int_0^\infty e^{-t}(1-at/k)^k\,dt .
$$

For odd $k$, use $(1-at/k)^k\le e^{-at}$ up to $k/a$ and the nonpositive tail thereafter. For $k=2$, the bound follows from $(1+a)(1-a+a^2/2)=1-a^2(1-a)/2$. For even $k\ge4$ the tail of the polynomial integrand is positive, so it must be estimated. Its integral beyond $k/a$ equals $e^{-k/a}(a/k)^k k!$. On $0\le t\le1$, the difference between the exponential and polynomial integrands has integral at least $e^{-2}a^2/(12k)$. Indeed $\log(1-u)\le-u-u^2/2$ for $0\le u<1$, and $1-e^{-v}\ge v/2$ for $0\le v\le1$. Apply these with $u=at/k$ and $v=a^2t^2/(2k)$ and integrate $e^{-(1+a)t}a^2t^2/(4k)$. On the rest of $[0,k/a]$ the difference is nonnegative. The tail is strictly smaller than this deficit since

$$
 k e^{-k} k!/k^k\le 4e^{-4}\,24/4^4=3e^{-4}/8<e^{-2}/12,
$$

and $a^k\le a^2$, $e^{-k/a}\le e^{-k}$. The factors $k e^{-k}$ and $k!/k^k$ decrease for integers $k\ge1$. This proves the bound in all cases, including $a=0$ by direct substitution.

## The sharp threshold

Take the two branches of $G$. Let $x_i=|z_{i0}|^2$, $y_i=|z_{i1}|^2$, $a=\sum x_i$, $b=\sum y_i=1-a$. The off-diagonal matrix of projected single-particle overlaps between the disjoint branches has rank at most one. Its permanent therefore has absolute value $n!\prod_i\sqrt{x_iy_i}$. For $n\ge3$ the vacuum probability in $G$ satisfies

$$
 \Pr_G(N_z=0)
 \le\frac{3}{2(2+ab)}+\frac{n!}{n^n}(ab)^{n/2}
 \le\frac34 .
$$

The first inequality uses the Fock-branch bound and arithmetic-geometric mean separately in each branch. For the second, the deficit of the rational term from $3/4$ is $3ab/[4(2+ab)]\ge ab/3$, since $ab\le1/4$. The interference term is at most $2ab/9$, since $n!/n^n\le 2/9$ and $(ab)^{n/2}\le ab$. These estimates include endpoints.

For $n=2$, $\langle N_z\rangle_G=1/2$ and the probability of both photons occupying $z$ is $|z_{10}z_{20}+z_{11}z_{21}|^2\le1/4$ by Cauchy–Schwarz on the two pairs and arithmetic-geometric mean. Thus $\Pr(N_z=0)=1-\langle N_z\rangle+\Pr(N_z=2)\le3/4$.

For every $n\ge2$ equality is attained for $z=(e_{10}+e_{20})/\sqrt2$. In the all-zero branch the first two photons bunch in the balanced mode basis, leaving $z$ empty with probability $1/2$. In the all-one branch it is always empty. Their cross term is zero. If $Q_z$ denotes the vacuum projector, the maximum fidelity over states supported in that sector is $\|Q_zG\|^2$, attained by $Q_zG/\|Q_zG\|$. Missing one one-particle direction is equivalent to this vacuum support since $N_z$ is positive. This proves statement 1 without assuming the maximizing state is itself preparable by an optical herald.

For statement 2, write $q=\Pr_\rho(N_z>0)$ and $p=\Pr_G(N_z>0)\ge1/4$. Projection onto the two sectors and Cauchy–Schwarz give $\sqrt F\le\sqrt{(1-p)(1-q)}+\sqrt{pq}$, also for mixed states by purification. For $q<1/4$ the right side decreases with $p\ge1/4$, so $\sqrt F\le(\sqrt{3(1-q)}+\sqrt q)/2$. Inverting on $q\in[0,1/4)$ gives $q\ge(\sqrt F-\sqrt{3(1-F)})^2/4$. For $q\ge1/4$ this lower bound holds directly. Finally $\langle N_z\rangle\ge q$.

## Heralding with one imperfect packet

The apparatus acts as the identity on internal labels, and detects spatial occupations only. The $n$ retained logical qubits each use two fixed rails. The fidelity numerator tests one photon per pair and GHZ on the logical qubits, acting as the identity on their internal labels. This observable, and the herald probability, preserve the total number of photons in the internal subspace orthogonal to $\phi$. Both are affine in the distinguished input's density matrix. Its matched and orthogonal sectors therefore enter with weights $s,1-s$. On the orthogonal sector the spatial statistics are independent of which orthogonal pure packet labels the distinguished photon, since it is the only one of that species.

Write $p_m,p_d$ for the same herald's probabilities with a matched or orthogonally tagged input. Erasing that one tag acts as $\sqrt{2n}$ times projection onto the symmetric subspace in ordered spatial particle slots, on a state symmetric in the $2n-1$ ordinary particles. Thus its squared operator norm is at most $2n$. Equivalently, on a normalized tagged basis state the map adds the marked photon in its spatial mode with factor $\sqrt{k+1}$ when $k$ ordinary photons occupy that mode. Erasure takes the input with all distinct occupied *spatial* ports to the matched input with unit amplitude. It commutes with the interferometer and spatial occupation projection, giving $p_m\le2n p_d$.

In the orthogonally tagged experiment resolve the detector count further by species. If the tagged photon was detected, the survivors use at most $2n-1$ signal directions, the projections of the ordinary input columns. Statement 1 bounds the fidelity by $3/4$. If the tag survives, at fixed resolved detector counts the tagged and ordinary spatial states factor because their species are distinguishable and evolve independently. Within the correct pair occupancy sector the tag's location in a particular pair defines an orthogonal internal record. In each such sector the tagged qubit factors across that cut; GHZ has squared product overlap at most $1/2$. Summing over tag locations and allowing pair-occupancy leakage preserves that upper bound. Thus the tagged branch incurs error weight at least $p_d/4$.

For a nonzero event and $s<1$ this gives $1-F_h\ge (1-s)p_d/[4(sp_m+(1-s)p_d)]$, yielding statement 3. Controlled local rail rotations, including an independently chosen correction per accepted record, preserve all the estimates. The result covers one differing independent packet and unresolved detectors. Tag-sensitive optical control and correlated sources require other hypotheses.

## Exact degradation law for a balanced cyclic source

At site $j$, mix two single photons on a balanced beamsplitter with upper and lower branches $u_j,v_j$. Tap half the light from each branch. Keep the untapped rails as a qubit. Send the upper tap to detector group $j$ and the lower tap to group $j+1$ modulo $n$. Each group mixes its two incoming paths on a balanced beamsplitter. Accept exactly one photon in each detector group and correct the relative phase using the recorded signs. For identical inputs each site supplies $(u_j^{\dagger 2}-v_j^{\dagger 2})/2$ in creation-operator notation. Each accepted record requires that all sites send the same branch. Within that record, each of the two signal strings has amplitude of modulus $(2\sqrt2)^{-n}$. There are $2^n$ records and their total ideal probability is $R_n=2/4^n$. [Balanced-source constructions](https://arxiv.org/abs/2310.10291)

For this specific circuit and these accepted records, write $P$ for the total click probability and $F$ for the corrected, pooled conditional fidelity. With the single differing input described above,

$$
 P=R_n\left[1+\frac{(n-1)(1-s)}4\right],\qquad
 PF=R_n\frac{3+5s}{8},\qquad
 F=\frac{3+5s}{2[n+3-(n-1)s]} .
$$

For a proof, first completely tag one input. For $P$ sum over the two ports at each detector group. This projector commutes with the final beamsplitters. Before those beamsplitters it is diagonal in path occupations, so the two orientations of each ordinary site's bunched pair have ordinary probabilities $1/2$. If each site sends exactly one photon to detection, the two possible global orientations contribute $2(1/4)^n$, unchanged by the tag. Otherwise only the tagged site can supply two counts to distinct groups; this happens with probability $1/8$. One ordinary site, in $n-1$ possible positions, then sends neither photon with probability $1/4$. On either segment between these sites every other orientation is forced by continuing from the already occupied detector group. Each of the remaining $n-2$ sites has probability $1/4$ to send one photon in the required direction. These possibilities are disjoint, giving $P_d=R_n[1+(n-1)/4]$.

Only the all-zero and all-one signal strings can contribute to the GHZ numerator. Each requires one survivor at every site. For either string and any fixed accepted detector record the $n-1$ ordinary sites force the common tap orientation, including at the tagged site. If one of the two photons at that site chose the opposite rail, its retained string or its only available detector group would be wrong. Write $\alpha$ for the matched amplitude of one string at this record, absorbing the known phase correction. Each tagged alternative has amplitude $\alpha/2$ because the two assignments of the distinguished photon to the kept or detected output are now distinguishable. If the tag survives in its own qubit, the two strings carry the same hidden record and add coherently. Their GHZ numerator is $|\alpha|^2/2$. If the tag is detected, the two strings put it in different groups, including at $n=2$; they give a further $|\alpha|^2/4$ in total. The matched probability of the record is $2|\alpha|^2$. Thus $(PF)_d=3R_n/8$. Mixing matched and tagged sectors with weights $s,1-s$ proves all three formulas.

For instance $F\ge0.9$ is equivalent to $1-s\le4/(9n+16)$. At four qubits this requires $s\ge12/13$; at one hundred it requires $s\ge228/229$. These are squared packet overlaps for this circuit with one imperfect input. Extra accepted clicks can arise from wrong signal occupations, even with ideal lossless hardware.

The ideal reference construction comes from Chin and collaborators; the official D42 summary reports the all-size optimum in an extended run. The present study concerns modal fidelity and imperfect sources. It claims no new ideal success record and no benchmark source-cutoff priority. The earlier three-photon work and the public D42 summary were seen and are credited here. [Chin, Karczewski and Kim](https://arxiv.org/abs/2310.10291) · [Chin, Ryu and Kim](https://arxiv.org/abs/2406.10830) · [Problem 97 dataset and terms](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-lo-ghzn-generation)

Partial distinguishability and leakage are established topics in photonic state preparation. Shaw, Jones, Yard and Laing simulate heralded Bell sources while retaining the leakage sector. Wiesner and collaborators study loss, distinguishability and multiple emissions in three-party GHZ fusion. Van Dijk and collaborators also report fidelity degradation for photonic Bell and GHZ generation. Our claims concern the geometric maximum over missing-mode states at every size, the bound for every static interferometer in the stated one-imperfect-packet model, and the formula for the specific cyclic circuit above. [Shaw et al.](https://arxiv.org/abs/2305.08452) · [Wiesner et al.](https://arxiv.org/abs/2406.18257) · [Van Dijk et al.](https://doi.org/10.1051/epjconf/202638904007)
