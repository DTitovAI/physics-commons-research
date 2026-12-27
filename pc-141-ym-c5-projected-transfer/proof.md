# From one symmetry sector to the physical time spectrum of four-dimensional SU(3) Wilson theory

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/) · Partial result

## 1. Comparison theorem

Use axes $t,x,y,z$, lattice spacing one, independent probability Haar reference on the positively oriented links, inverses on reversed links, and weight $\exp(b\sum_p\operatorname{ReTr}U_p)$ counting each elementary square once. Here $0<b<\infty$ is fixed, $\beta_W=3b$. Take periodic spatial sections $L\times L\times M$ in that order. For simplicity use even lengths at least 16 throughout. Normalize the physical time transfer $S$ by its largest eigenvalue. Denote the vacuum by $\Omega$. We project onto the following three invariant subspaces.

* invariance under $G=\mathbb Z_L^2$ translating $x,y$ by **unit** steps, with no restriction on longitudinal momentum,
* invariance under the three spatial center seam changes ($\mathbb Z_3^3$, zero electric flux),
* even parity for charge conjugation $C$ (complex conjugation of the links, acting **linearly** on observables).

The three projections commute. Let $P$ be their product. Charge conjugation normalizes the center group. Put
$$
 g_{L,M}=-\log\|S|_{P{\cal H}\ominus\mathbb C\Omega}\|,\qquad
 D(b)=\limsup_{L\to\infty}\limsup_{M\to\infty}g_{L,M}.                     \tag{1}
$$
A zero norm has log-gap $+\infty$. Use $P^{\rm both}$ and $D^{\rm both}$ when the last projection is omitted.

**Theorem.** Fix $\delta>0$. Consider any sequence $L\to\infty$ with, for each such $L$, a sequence $M\to\infty$ on which $g_{L,M}\ge\delta$. Take periodic time to infinity first for each finite section. Then take any local subsequential limit down each resulting long tube ($M\to\infty$), then any local subsequential limit $\mu$ as $L\to\infty$. These are unconditioned periodic limits by diagonal extraction. All spatial and temporal side lengths may be chosen even.

1. In the physical site reconstruction of $\mu$ the normalized transfer $T$ is injective. Write $H=-\log T$, $Q={\bf1}_{\{1\}}(T)$. Then
   $$
   \|T(1-Q)\|\le e^{-\delta/2},\qquad
   \operatorname{rank}Q_+=1,\qquad \operatorname{rank}Q_-\le1,              \tag{2}
   $$
   where the subscripts on $Q$ denote charge parity. In particular for every physical future cylinder $F$, writing $v=[F]$,
   $$
   0\le\langle v,T^n v\rangle-\|Qv\|^2
      \le e^{-n\delta/2}(\|v\|^2-\|Qv\|^2),\qquad n\ge0 .                  \tag{3}
   $$
   There is no prefactor depending on the support, transverse area or momentum.
2. Either $\mu$ is pure with simple vacuum, or it is the equal mixture of two distinct pure phases exchanged by $C$. Each phase has simple vacuum and mass at least $\delta/2$. In the second case the individual phases are selected components. Their realization as direct periodic limits is not asserted.
3. The two-phase alternative is excluded if the same hypothesis uses $P^{\rm both}$. With $P$ alone there is also a static test in (12) below that is necessary and sufficient for purity of the indicated limit.

Thus any $0<\delta<D(b)$ gives the conclusion on suitable subsequences. For the two-parity test the conclusion includes every part of C5 at that $b$. There is also an unconditional restriction
$$
                 0\le D^{\rm both}(b)\le D(b)\le K/\sqrt b                 \tag{4}
$$
for all sufficiently large $b$, with an unspecified absolute constant. The input $D(b)>0$ is **not** established at weak coupling.

The comparison requires the two diverging spatial scales in (1). It gives no comparison of the two sector gaps on a single cube. A trace version of the input is given in Section 7.

## 2. Finite cuts and the long tube

We recall the transfer construction to specify which restrictions of the spectrum enter. On any transverse torus, use spatial link arrays $X$ and the gauge-invariant subspace of Haar $L^2$. The unnormalized transfer is the restriction of
$$
 A(X,Y)=v(X)\,K(X,Y)\,v(Y),\qquad
 K(X,Y)=\prod_e e^{b\operatorname{ReTr}(X_eY_e^*)},
$$
where $v$ is the square root of the spatial plaquette weight. Align links along the transfer direction, leaving a seam at which one averages vertex gauges. This averaging is a commuting orthogonal projection. Thus the periodic integral is the trace on the physical space. The real entry exponential expansion gives a positive trace-class kernel (the feature squared norms sum to its integrated diagonal). Strict positivity of the kernel gives a simple strictly positive top vector by the absolute-value comparison and orthogonality. The vector is invariant under all listed symmetries. Moving a center seam is a gauge change, and the changes at the two ends of a crossing plaquette cancel. See also [#6471, Section 1](https://github.com/DTitovAI/physics-commons-research/blob/5bde2eb4c4fcb1dca8d14f4fad34809c0d6aa69d/pc-141-ym-e7-electric-sectors/1-sectors.md).

Take time to infinity. Inserting bounded cylinders in fixed slabs and using convergence of the long normalized complement to the top projection gives the vacuum law. More explicitly the normalized powers converge to that projection in trace norm by the summable eigenvalues. A finite slab gives a bounded integral operator, or a multiplier at thickness zero. Cutting at time zero and integrating the future half with the far top vector gives the site vector of a physical future test. Gluing two such halves with $n$ steps between them yields
$$
            c_F(n)=\mathbb E\,\overline{\theta F}\,\tau_t^n F
                  =\langle [F],S^n[F]\rangle ,
$$
where $\theta$ reflects arguments in time zero and $\tau_i$ translates supports forward. The construction intertwines the spatial symmetries. For tests of finite spatial extent in a proper arc of each cycle, center seams can be placed outside the support and kept there throughout the time slab. Such vectors have zero flux.

Fix $L$, take the indicated $M$ limit, and denote its law on $\mathbb Z_t\times G\times\mathbb Z_z$ by $\nu$. Its finite-link conditional densities are the local Wilson densities because finite resampling kernels preserve continuous cylinders and the identities pass to the limit. Translation, gauge and charge invariance and the coordinate site and bond reflection inequalities pass from the ordinary periodic cuts. In a noncompact coordinate, site reflection gives the Hilbert seminorm and the forward step is symmetric. Cauchy–Schwarz gives $\|T^n f\|^2\le\|f\|\|T^{2n} f\|$ in this seminorm. Iteration and boundedness by the cylinder sup norm give descent and contractivity. Bond reflection gives nonnegativity. These arguments apply in both $t$ and $z$.

Let $P_G$ average compact translations. For a gauge-invariant, continuous, even future cylinder $B$ supported in proper short transverse arcs, use the finite-volume bound on $P_G B$ after centering and pass to $\nu$:
$$
 0\le c_{P_G B}(n)-|\nu B|^2
     \le e^{-n\delta}\big(c_{P_G B}(0)-|\nu B|^2\big).                     \tag{5}
$$
For clarity, at finite $M$ the top component of the projected vector is its vacuum expectation. The squared norm off that component is the centered zeroth moment, so applying the spectral bound $e^{-n\delta}$ gives (5) before passage to the limit.

Here and below $c$ uses the law in force. A short arc will mean an interval of at most $\lfloor L/4\rfloor$ consecutive layers, containing both endpoints of every used link in that direction. The unaveraged test is the one subject to this support restriction. Before passing to the limit any fixed span in $z$ fits away from a seam. With the two-parity input (5) also holds for odd tests. No mixing hypothesis on $\nu$ is imposed. In particular $P_G$ commutes with time translation and time reflection, so its use in either the probability or the reconstructed inner product gives the same averaged cylinder.

## 3. Removal of compact modulations of the stationary means

Write $J_z F=\mathbb E_\nu(F\mid\mathcal I_z)$, with $\mathcal I_z$ the ordinary probability invariant field under the single shift $\tau_z$. We need
$$
 J_z\theta F=J_z F,\qquad J_z\tau_i F=J_z F\quad(i=t,x,y)                  \tag{6}
$$
for gauge-invariant cylinders short in $x,y$. For the time assertions no transverse restriction is needed. It is important here that $x,y$ are still finite circles. Invariance of the *law* under the circles by itself would not give (6).

### 3.1. A periodic variance inequality

Use the cut kernels of [Jinbo Zhang, #4243, coordinate reflections](https://github.com/powerofjinbo/wilson-perimeter/blob/38a7c57fc115c9e8701e7adc8912a5fde8c98c05/submission/wilson_perimeter.tex) and [Jinchen He, #7939, Sections 2–5](https://github.com/Greyyy-HJC/PC-141-C5/blob/36625635d8dd14b231e016438201739abb375f28/README.md). The point here is a **single cut in a periodic trace**, with no boundary prefactor and no need to grow the period in the direction of the cut.

Choose $i=t,x$ or $y$ as transfer direction with period $a$, and a finite patch $J$ of transverse links. Align along $i$ across the cut. Write $u,v'$ for the restrictions of the two outer arrays to $J$. For thickness $h=1$ use $D=K_J(u,v')$. For $h=2$ integrate a middle patch $w$ on $J$, retaining the middle exterior $R$, and use
$$
 D_R(u,v')=\int K_J(u,w)V_R(w)K_J(w,v')\,dw .
$$
$V_R$ is the product of the spatial weights meeting the middle patch. In the first case $R$ is empty. Take a real skew polynomial kernel $N_R(u,v')$ in the outer entries of bounded degree with continuous local coefficients in $R$. Average its arguments over simultaneous transverse vertex gauges. The insertion $u_*=N_R/D_R$ in the aligned arrays is a bounded gauge-invariant observable on the original links.

The relative bilinear norm of $N_R$ against $D_R$ is bounded by some $B$ uniformly in $R$. Indeed $K_J$ preserves each finite space of polynomials of degree at most $d$ by the Haar substitution $v'_e=u_e h_e$. It is injective there by the real entry expansion, which tests every monomial. Thus any basis polynomial is $K_J q$ and pairing against it costs at most $\|q\|_2\|K_J f\|_2$. Use $K_J^2\le\|K_J\|K_J$ for thickness one, and $D_R\ge(\min V_R)K_J^2$ as forms for thickness two. Expand the numerator in this fixed basis. All constants may depend on the patch, kernel and $b$. On the completion for the $D_R$ form the perturbation is skew-adjoint, so $D_R+sN_R$ has relative norm at most $\sqrt{1+B^2s^2}$ for real $s$.

Place copies on the **same** cut at sufficiently separated longitudinal shifts so that the patches with collars are disjoint, with no middle plaquette touching two patches. Use arbitrary real coefficients $a_j$. Replacing the integrand by its product with $\prod_j(1+s a_j u_{*,j})$ gives a modified slab operator $A_s$. Then
$$
 |\langle f,A_s g\rangle|
 \le \prod_j(1+B^2s^2a_j^2)^{1/2}
       \langle f,A^h f\rangle^{1/2}\langle g,A^h g\rangle^{1/2}.
$$
For a bond use the tensor product on the patches and untouched links. For a site fix the exterior $R$ of all middle patches. Their integrations give the perturbed factors, with all remaining crossing factors through the fixed middle links forming a positive rank-one kernel on the other outer variables. The unused middle weights are positive scalars. Include the identical end multipliers, take the tensor estimate at fixed exterior and apply Cauchy–Schwarz in $R$. The two unperturbed diagonal forms integrate to those of $A^2$. This is the local comparison from He, adapted here to the transverse torus. The modified kernel respects simultaneous gauge changes. The seam implementing the gauge projection can be taken outside the slab.

Close this inequality against $A^{a-h}$ in an orthonormal physical eigenbasis. The normalized expectation of the product is bounded in modulus by the displayed product of square roots since the unperturbed sum is exactly $\operatorname{Tr}_{\rm phys}A^a$. Equality holds at $s=0$. The second derivative there gives
$$
 \mathbb E\left|\sum_j a_j u_{*,j}\right|^2
       \le (B^2+\|u_*\|_\infty^2)\sum_j a_j^2 .                          \tag{7}
$$
Indeed the product derivative counts all ordered distinct pairs and the diagonal terms are bounded separately. This bound first holds on finite periodic boxes. It passes to the tube for any fixed number of shifts. Splitting consecutive shifts into a fixed number of separated residue classes shows their mean tends to zero in $L^2$. The mean ergodic theorem gives $J_z u_*=0$.

### 3.2. Intervals versus winding observables

Here are details of how much reflection symmetry (7) gives. Disintegrate over $\mathcal I_z$. An invariant variable is measurable off every fixed finite set, by approximating it in ordinary $L^2$ by local functions and shifting the approximants away. The conditional laws therefore still obey the finite resampling equations and are invariant under finitely supported gauge changes. Use countable dense families of kernels and cuts in (7), then uniform polynomial approximation and antisymmetrization. In almost every conditional law, **every** continuous skew numerator over the indicated denominator has zero expectation. Each denominator has a positive minimum for fixed patch and parameters. For the passage to all the conditional laws one can use a countable dense algebra of cylinders both as exterior tests in the resampling identities and for the cut numerators. Regular conditional laws exist on the compact metric configuration space. Common frame averaging may be dropped in the expectation because finite gauge changes at the reference layer act by common changes on the aligned arrays.

On a finite interval align the transverse links by products of the direction-$i$ links along each column from a reference layer. The resulting arrays have a common frame freedom. Changing the reference changes all frames together, immaterial after this averaging. In conditional patch integrations first retain every direction-$i$ link. The alignment then only left and right translates the integrated Haar variables. Nearest-layer interactions are the matched $K$ factors and the remaining weights within a layer are spatial. We use no gauge choice around an entire circle.

We spell out the depth reduction from He, Section 5, because applying an infinite-axis theorem directly to a finite circle would leave a gap. Inside a reflection-symmetric interval with unused layers outside, consider a product of a left and a right test, read outwards from the cut. At a site the middle layer is shared. At a bond the adjacent arrays have depth zero. Products span a uniformly dense algebra. A gauge-invariant test in original links has this array description after alignment.

* At a bond of depth zero multiply the antisymmetric test by $K_J$ to obtain a skew numerator. At a site of depth one integrate the common middle patch conditionally. The reflected difference integrated with $K_J(u,w)V_R(w)K_J(w,v')$ is skew in $u,v'$, with denominator $D_R$. A site test on the middle layer alone is fixed.
* At maximum depth $r\ge2$, choose matching patches containing all used links at depth $r$ on the two sides. Integrate the patches $x'$ at depth $r-1$ conditionally, keeping the depth-$r$ variables $z'$ and the other retained parameters $\xi$. The two integrations do not interact. The one-side numerator is
  $$
  \int K_J(x',z')H(x',\xi)F(x',z',\xi)\,dx',
  $$
  where $H>0$ is continuous with no dependence on $z'$. Approximate this integral uniformly by $\int K_J(x',z')p(x',\xi)\,dx'$ using polynomial density in $z'$ and inversion on the finite polynomial spaces above. Replacing $F$ by $p/H$ removes depth $r$. Use the same rule in the reflected expression. Conditional denominators are unchanged and bounded away from zero. Products converge since the integrated approximants stay bounded.
* For the remaining bond of depth one, integrate the two adjacent patches. The extra factor in the numerator is $K_J(x',y')$ between those patches. Expand it uniformly in finite sums of matching polynomial factors $p_j(x')p_j(y')$ by the exponential series. Absorb them into the respective tests and approximate each one-side integral as above. Undoing integration gives depth-zero terms divided by the original $K_J(x',y')$ since the original conditional normalizer is retained. After antisymmetrization these are the allowed skew tests, enlarging $J$ to cover all parameters by multiplying numerator and denominator by the same missing symmetric factors. First take the one-side limits for each fixed sum, then the kernel limit.

Thus the conditional means are invariant under these reflections. For a short interval reflect first in its midpoint and then in the plane half a step farther along the axis. The symmetric hulls need at most two more layers, leaving an unused interval on the circle. The composition is a unit translation. For arbitrary finite time support any needed symmetric interval is available. This proves (6). No conclusion about a test winding around a compact axis is required.

## 4. Recovering the decay rate without a transverse loss

For any two gauge-invariant cylinders $A,B$ on the tube,
$$
 \lim_{r\to\infty}\nu(A\,\tau_z^r B)=\nu((J_z A)(J_z B)).                \tag{8}
$$
Indeed, once the supports are separated the left side before the limit is a matrix element of a power of the positive $z$ transfer, by putting the first support behind a site cut and the second ahead. The exponent differs from $r$ by a fixed integer. The limit therefore exists, and its Cesaro value is the displayed expression by the ordinary mean ergodic theorem. No factorization of the conditional means has been assumed.

Let $F$ be a short physical future cylinder, of either charge parity. First suppose $J_z F=0$. Use
$$
               B_r=F\,\tau_z^r\overline F .
$$
It is even and short. In (5) the centering term tends to zero by (8). Use the projection identity to expand $c_{P_G B_r}(n)$ as a single average over $g\in G$. Before taking $r\to\infty$ each term is exactly $\nu(A_g\tau_z^r\overline{A_g})$ with $A_g=\overline{\theta F}\,\tau_t^n gF$. Thus
$$
 W_F(n)=\frac1{|G|}\sum_{g\in G}
       \|J_z(\overline{\theta F}\,\tau_t^n gF)\|_{L^2(\nu)}^2
 \ \le\ e^{-n\delta}W_F(0).                                             \tag{9}
$$
The composite inside $J_z$ can occupy distant transverse intervals. We used only (8) on that composite. By the identity summand and Jensen,
$$
                  c_F(n)^2\le |G| e^{-n\delta}W_F(0).
$$
The positive time spectral measure of $[F]$ assigns no mass to $(e^{-\delta/2},1]$ because positive mass above any strictly larger threshold would contradict this bound for large $n$. Hence $c_F(n)\le e^{-n\delta/2}c_F(0)$. This step is done at **fixed** $L$.

For general $F$ use $F_k=F-k^{-1}\sum_{j=1}^k\tau_z^j F$. It is still short and has the same charge parity, with $J_z F_k=0$. In ordinary $L^2$, $F_k\to F-J_z F$. The operation $J_z$ commutes with time shift and time reflection, which by (6) fix $J_z F$. Taking $k\to\infty$ in the bound for $F_k$ gives
$$
       0\le c_F(n)-\|J_z F\|_2^2
       \le e^{-n\delta/2}\big(c_F(0)-\|J_z F\|_2^2\big).                  \tag{10}
$$
In particular this identifies the stationary contribution. Parities are orthogonal under both forms by charge invariance, extending (10) to arbitrary short $F$.

## 5. How many stationary directions survive?

For an even short test $F$, (6) gives $J_zP_GF=J_zF$. In ordinary $L^2$ the averages along $z$ of $P_G F$ converge to $J_z F$. Each such finite average obeys (5), since averaging along $z$ preserves shortness and parity. Let the averaging length grow at fixed $n>0$. By (6) both reflected moments tend to $\|J_z F\|_2^2$. This proves
$$
                        J_z F=\nu F
 \quad\text{for even short }F .                                        \tag{11}
$$
With $P^{\rm both}$ this also applies to odd $F$.

For two odd tests $F,H'$ in common short intervals apply (11) to $F\,\tau_z^r\overline{H'}$ and average in $r$. Since $F$ is bounded, the mean ergodic theorem and conditional expectation give $J_z F\,\overline{J_z H'}$ constant almost surely. For any finite collection in common short intervals its $J_z$ Gram matrix has rank at most one because the random outer product equals its expectation almost surely. This includes tests at different bounded depths. In particular an odd invariant mean cannot be discarded just because its expectation is zero.

Now take the outer limit. For each fixed finite collection the common-interval condition holds eventually. Equation (10) bounds the error of replacing the tube stationary moments by time-$n$ moments by $e^{-n\delta/2}\|F\|_\infty^2$ uniformly there. Hence their limits are exactly the stationary moments of the final law by first passing at fixed $n$, then sending $n$ to infinity. Use polarization for off-diagonal entries. Rank at most one is closed for each finite Gram matrix. Equations (10) and (11) and density now give (2) and (3), with a trivial odd stationary space under the two-parity hypothesis. This argument never interchanges a growing transverse area with the large-$n$ root estimate.

## 6. Direct limits, pure components and a static test

To see the direct-limit assertion, use a countable dense list of local tests. Approximate the first $j$ of them within $1/j$ at each successive selection, first choosing $L$, then $M$, then the time period, all tending to infinity. This uses the unconditioned periodic weights throughout. Standard finite cuts apply in any of the four directions on this sequence, with a distant gauge seam. No axis permutation of the limiting law is needed.

For injectivity use [Huai-Ming Yu, #4684, Section 2.2](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C5/proof.md). The local argument applies to this rectangular sequence. In the auxiliary temporal gauge site space, slice multipliers have norm at most the sup norm by site reflection. Deleting the crossing factors for a fixed finite link patch leaves a positive bond form $B_0$ by the product kernels and distant gauge projection. This passes to cylinders since the deletion is bounded and local. With $r$ the vector of real and imaginary entries on the patch, the restored transfer form is
$$
 \langle v,Tv\rangle
    =\sum_\alpha b^{|\alpha|}B_0(r^\alpha v,r^\alpha v)/\alpha!.
$$
The constant term bounds $B_0$ by the site form, and bounded multipliers and factorial tails give convergence on the completion. A null vector stays null after any slice monomial multiplication by shifting indices. It is therefore orthogonal to all products of slice polynomials with shifted future vectors, whose span is dense. Indeed in the aligned arrays we can split off slice zero from every future monomial, leaving a slice monomial times a one-step translate. These monomials are dense. The auxiliary kernel is trivial, as is its restriction to the reducing physical space. This justifies the logarithm on its spectral domain.

Apply [He, #7939, Sections 1 and 6](https://github.com/Greyyy-HJC/PC-141-C5/blob/36625635d8dd14b231e016438201739abb375f28/README.md) on the **fully infinite lattice**. The stationary space identifies with the probability $L^2$ of the translation-invariant field. Almost every component is a mixing extremal Gibbs law with site and bond reflection positivity. The identification sends $Q[F]$ to the conditional mean of $F$ and hence intertwines $C$. Thus (2) leaves one atom, or two atoms necessarily exchanged by $C$ with equal masses, since only constants are even there. In the latter case the physical reconstruction is the weighted direct sum of those of the two phases. Indeed the map to the pair of cylinder classes is isometric by the mixture formula. Approximating each invariant indicator in ordinary $L^2$ by bounded gauge-invariant cylinders translated into the future and multiplying by a bounded test gives density in each summand. Gauge averaging is allowed because both phases are gauge invariant. Ordinary $L^2$ convergence implies site-norm convergence by reflection and Cauchy–Schwarz. This also transfers injectivity and (2) to the phases.

Let $\nu_L$ denote the actual tube limits in the theorem. Under the even-sector hypothesis, the direct limit is pure precisely when for every fixed continuous local gauge-invariant odd test $F$
$$
               \lim_{L\to\infty}\nu_L(|P_G F|^2)=0 .                       \tag{12}
$$
This uses ordinary squared moduli with no reflected time separation. Equivalently use any countable uniformly dense such list on finite supports. If (12) holds, $\|J_z F\|_2\le\|P_GF\|_2$ by (6), so the outer odd stationary Gram forms vanish. Conversely if $\mu$ is pure, it is mixing by He and $\mu F=0$. For fixed $k$, $P_G$ absorbs the first $k$ shifts' average along $x$ and is contractive in ordinary $L^2$. The limsup in (12) is bounded above by the squared norm of that length-$k$ average under $\mu$. This tends to zero as $k\to\infty$. The criterion involves local tests of arbitrary fixed depth and does not assert that one plaquette suffices.

## 7. A trace input and a weak-coupling obstruction

Write $A_j=\operatorname{Tr}(P A^j)$ with $A$ the unnormalized physical **time** transfer. The same formulas apply with $P^{\rm both}$. These are averages of traces with a transverse translation and center twist at the seam, also allowing charge conjugation in the even case. All group actions commute with $A$. The average is the orthogonal projection even though individual center changes need not commute with conjugation. If $r=\exp(-g_{L,M})$, the ratios to the top eigenvalue in the projected complement are numbers $r_i\le r$. For $R_j=\sum r_i^j$,
$$
 r^j \le R_j\le \frac{A_j^2}{A_{2j}}-1
       =\frac{(1+R_j)^2}{1+R_{2j}}-1\le 2R_j+R_j^2 .                     \tag{13}
$$
The lower inequality uses $R_{2j}\le R_j$. In particular a deficit at most $\exp(-j\delta)$ at **any** positive integer $j$ certifies $g_{L,M}\ge\delta$ in that box. For any strict slack $g_{L,M}>\delta$ a sufficiently large $j$ works since $R_j\le r^{j-1}R_1$. The hypothesis along the sequences can therefore be given entirely in terms of restricted trace ratios with box-dependent periods. No tractability or lower bound on the accuracy of available measurements is implied.

For (4), take any $\delta$ strictly between zero and $D(b)$ (nothing to prove if the latter vanishes). The corresponding direct limit satisfies (2). Use the norm trial at the largest dyadic $R\le\sqrt b$ from [#6542, Sections 1.1–1.4](https://github.com/DTitovAI/physics-commons-research/blob/cab7bcdb8c85c704eeadf6a2689cb2afc1875bc6/pc-141-ym-c12-transfer-intervals/1-trials.md), with the input check in [#10078, Section 7](https://github.com/DTitovAI/physics-commons-research/blob/387108828e1c680ce27db2f83bf5f60a576b0e52/pc-141-ym-c12-momentum-axis/proof.md). We use only the earlier local inequalities
$$
 \mathbb E\operatorname{Var}(f\mid\text{outside a finite link set})\ge d_*>0,\qquad
 \langle[f],(1-T)[f]\rangle\le K_0/R
$$
for a bounded gauge-invariant slice trial, with uniform constants at sufficiently large $b$. To check the geometry change, the smoothing inequality uses the adjacent deleted form, available by direct periodic cuts in every coordinate. The rectangle argument uses those axial transfers, choosing the direction for each lag and using uniform bounds over the finitely many orientations. The remaining frame and trial estimates use local geometry, auxiliary noise and finite-link resampling. There is no need for a diagonal cut, equality of different axial expectations, or purity. The trial is applied **after** all periods diverge.

For a time-zero trial the ordinary time-shift ergodic average is measurable off the indicated finite set by using sufficiently late translates. Its squared norm equals $\|Q[f]\|^2$ by comparing the Cesaro time correlations in the two spaces. Consequently $\|(1-Q)[f]\|^2\ge d_*$, also in a mixed limit. By (2),
$$
              (1-e^{-\delta/2})d_*\le K_0/R .
$$
As $R>\sqrt b/2$ this proves (4) by taking the supremum over $\delta$. In particular the smaller symmetry sector cannot have a uniform order-one gap along these limits as $b$ grows.

## 8. Relation to previous results and scope

* [#6476, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/5-band.md) gives low-energy bands and a test on dense families in both parities. [#7222](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/8b15730a99126ef0db9ef4d02c82d73ce2d493d6/ym-c5/proof.md) and [#8985](https://github.com/xiaohuang-6/pc-141-ym-c5-sharp-neutral-spectrum/blob/2a7da85873cc10754b8c875d7f057ee0cb197448/proof.md) give explicit band estimates. The latter also treats charge symmetry of components. Here (2) bounds the *entire* nonstationary spectrum from a restricted test and limits the possible stationary multiplicity to two.
* [#10078, Section 4](https://github.com/DTitovAI/physics-commons-research/blob/387108828e1c680ce27db2f83bf5f60a576b0e52/pc-141-ym-c12-momentum-axis/proof.md) adds support points in a mixing state. The present proof uses exact finite translation projections, a longitudinal separation before increasing the transverse periods, and conditional squares even when mixing is unknown.
* [#6471](https://github.com/DTitovAI/physics-commons-research/blob/5bde2eb4c4fcb1dca8d14f4fad34809c0d6aa69d/pc-141-ym-e7-electric-sectors/proof.md) compares sectors on the finite torus itself. [Yu, #4770](https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md) propagates a full-space purity input from one torus. [#9908](https://github.com/DTitovAI/physics-commons-research/blob/c19868e1d7e95d7245a0875777d127c7e2125738/pc-141-ym-e1-time-precision/proof.md) studies trace resolution. Formula (13) is elementary. The new comparison concerns which projected trace can suffice and what survives in the direct limit.

No lower bound on (1) at weak coupling, verification of (12) there, conclusion for every order of limits or continuum mass estimate is claimed. YM-C5 and PC-141 remain open.
