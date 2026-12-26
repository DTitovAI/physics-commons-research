# When an absorbing billiard remembers its preparation

**PC-8825.** We give a general criterion in terms of two-end survivor statistics and a geometric family of finite openings for which there is an exact test using only disk labels. In that family every finite directed graph without self-edges in which each vertex lies on a cycle can be used. The weights in the test come from the actual billiard. No Markov assumption on its disk labels is made.

A single primitive leading component suffices. Several leading components do not necessarily imply memory. Equal competing components linked in series can give a common law with a polynomial prefactor in survival. Equal components in parallel can retain memory. Even one communicating component can fail to give convergence through periodicity.

## 1. General test and conventions

Use the compact collision cylinders with grazing endpoints adjoined. Let $m$ be the smooth invariant collision probability of the closed billiard and $O$ the allowed departures, the complement of the hole. Set
$$
 B_n(f,g)=\int f(z)\prod_{j=0}^{n-1}1_O(T^jz)\ g(T^nz)\,dm(z),
 \qquad Z_n=B_n(1,1)>0 .
$$
The density $f\ge0$ is a preparation and $g$ a continuous terminal observable. We test after $n$ surviving steps, before killing the next departure. Write $P\mu=T_*(1_O\mu)$. A physical limiting law $\rho$ is conditionally invariant if $P\rho=\rho(O)\rho$ with $\rho(O)>0$. Singularities are ignored on null sets. Access at leading order means $\liminf B_n(f,1)/Z_n>0$. In particular every smooth strictly positive preparation has access. Mere ability to survive each finite time can be weaker.

Here is an iff test for **any** such hole. Form the probability $J_n$ of the pair of endpoints by dividing the joint survivor measure by $Z_n$. All smooth preparations with access have the same weak limit $\rho$ iff every weak cluster point of $J_n$ is a product $\xi\otimes\rho$, with the *same* right factor. The left factor can vary. Indeed test first $1$, then $1+\epsilon f$ for any smooth signed $f$ and small $\epsilon$, and subtract on a convergent subsequence. Density of smooth tests and of product sums gives necessity. Compactness and the access denominator give sufficiency. This also applies along subsequences to distinguish memory from oscillation. If $\rho(O)>0$ and $\rho$ does not charge the discontinuities of the killed step, the normalized recursion gives conditional invariance. If a particular density has only subleading access, the exact additional test for convergence to this $\rho$ is that its integral against the signed start marginal weighted by $g(T^nz)-\rho(g)$ be $o(B_n(f,1))$ for each $g$. Leading order alone cannot decide it.

A useful sufficient condition directly on the hole and the closed dynamics is the following spectral one. Suppose the killed transfer $P$ is bounded on a space containing smooth preparations $f m$ and acting continuously on a dense set of terminal tests including 1, with a simple positive leading eigenvalue $\lambda$, remaining spectral radius smaller, and leading projection $f m\mapsto a(f)\rho$ onto a probability, $a(1)>0$. Require that this eigenvector represents the physical killed action (for example by the boundary-null test above). Then the spectral decomposition gives $B_n(f,g)=\lambda^n a(f)\rho(g)+o(\lambda^n)$ on those tests. Uniform approximation of $g$ works by positivity and the mass estimate. The access class is exactly $a(f)>0$. If instead there are several uncoupled components with this property and the same maximal eigenvalue, and all remaining contributions are smaller order, the corresponding sum gives the limit mixture. Preparation dependence occurs precisely if the resulting normalized terminal measures can differ. Disjoint supports and independently variable ratios of their accessible masses suffice. This simple spectral condition does not settle ties connected by one-way transitions.

For the family below the product test reduces to a fixed-size matrix, and access to the leading channels has a geometric meaning.

## 2. A class of finite openings

Take a finite-horizon planar periodic dispersing billiard, modulo its periods. An explicit background on the unit square torus has disks of radii $2/5,1/5$ centered at $(0,0),(1/2,1/2)$. Irrational rays are dense. For primitive directions $(p,q)$ of squared length at least two, rows of first centers are spaced at most $1/\sqrt 2<4/5$ across the direction. For axial directions the two projected strips cover the transverse circle. Compactness gives finite horizon. The ball of radius $1/12$ about $(1/2,0)$ is free.

Place finitely many distinct centers there in a smaller ball, no three collinear, and add disjoint disks of common radius $a$ sufficiently small. The table remains a connected finite-horizon Sinai billiard with smooth strictly dispersing scatterers (the standard ergodic closed table, see [Demers and Liverani, Section 2](https://arxiv.org/abs/2606.10155)). We use the small-disk geometry of [the earlier deviation construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/9612). Here **keep only** the direct short flights from small disk $i$ to small disk $j$ in a specified directed edge set. Absorb all other departures. These are finite unions of collision regions bounded by tangencies and cylinder boundaries. The *hole* can be large. One can also view it as a single absorbing set with finitely many pieces. No trajectory is reinjected. We assume every vertex lies on a directed cycle and no self-edges. The short branches have no intervening disk by the positive center-to-line distances. Other lifts are excluded.

The following prescription uses only the map and the opening. Its justification occupies Sections 3–6.

* Give each strongly connected component its multiplicative pressure $\lambda_C$ for the geometrical weight (3) below. Put $\lambda=\max\lambda_C$, and call components attaining it critical. Let $k$ be the largest number of critical components on a directed path in the component graph. Let $p$ be a common multiple of all component periods.
* For each residue $r$ modulo $p$, form the matrix $W_r$ whose columns are starting disks and rows ending disks. Its entries are the limits of $B_n(1_i,1_j)/(n^{k-1}\lambda^n)$ for $n\equiv r$ (column $i$, row $j$). They exist, are nonnegative, and the total is positive in every residue. Sections 4–5 give an alternative evaluation by positive transfer operators, with no long-time hypothesis on the billiard.
* There is a common limiting conditional distribution for all preparations with leading access **iff the horizontal concatenation of the $W_r$ has rank one**. In particular a unique last critical component on the longest critical paths, if primitive, suffices. A higher rank within a residue witnesses preparation dependence there. Different one-dimensional terminal ranges between residues witness oscillation.

The rank criterion is finite in the number of observations. Its entries can involve limits of real functions. It is not a claim of a terminating algorithm for equality of arbitrary pressures.

## 3. The exact weight of a word

For a path $i_0,\ldots,i_n$ and any endpoint positions $q_0,q_n$ with arclengths $s,t$, solve at interior indices
$$
 q_j=C_{i_j}+aN\big(N(q_{j-1}-q_j)+N(q_{j+1}-q_j)\big),\qquad
 N(v)=v/|v|.                                                     \tag{1}
$$
Here $C_i$ is a center. For arbitrary choices in the closed disks the flight lengths $\ell_j=|q_{j+1}-q_j|$ and the norms of the sums in (1) are uniformly bounded below for small $a$. At the centers this follows from finiteness and no collinearity, including coincident neighboring labels on either side of a bounce. Hence (1) contracts by $O(a)$ in sup norm. This proves uniqueness and existence, also on half-infinite and bi-infinite paths. The interior incidence cosines $c_j$ are half the norms of the sums and uniformly positive. The endpoints require $c_0,c_n>0$, the cosines of the directions *towards the adjacent point* with the outward normals. Exactly on this set the chain is physical. Conversely reflection and visibility force (1). Equal labels at an index are understood on the chosen local lift.

All coordinate errors due to a distant boundary are exponentially small in the number of intervening indices. Iterate the local contraction from arbitrary common data on the shared interval until the boundary can influence the index. The same proof gives Lipschitz dependence on endpoint data, with the dependence of the adjacent interior point on its endpoint $O(a)$. At a free endpoint the direction to its neighbor differs by $O(a)$ from the center direction and has angular derivative $O(a)$ in the endpoint polar angle (or this Lipschitz bound). Thus visibility contains a uniform facing arc. Its boundary consists of two grazing points, by strict rotation of the relative angle.

Use collision coordinates $(s,p_0)$ with $p_0$ tangential velocity. The invariant volume is a fixed multiple of $ds\,dp_0$. Differentiate the sum of flight lengths in arclength variables. A mixed derivative in neighboring variables has modulus $c_jc_{j+1}/\ell_j$ on visible chains, since the Hessian of distance is projection perpendicular to the flight divided by its length. The diagonal at an interior vertex is
$2c_j/a+c_j^2(1/\ell_{j-1}+1/\ell_j)$,
using the curvature acceleration $-N(q_j-C_{i_j})/a$. The interior stations are critical in arclength. Their tridiagonal Hessian has elimination pivots $c_j D_j$ where
$$
 D_j=2/a+c_j(1/\ell_{j-1}+1/\ell_j)
       -c_j c_{j-1}/(\ell_{j-1}^2D_{j-1}),                       \tag{2}
$$
with no subtraction at $j=1$. They have $D_j\ge 2/a$ by induction for small $a$. The endpoint mixed derivative of the stationary length has modulus the product of the edge moduli divided by the interior determinant, by eliminating one interior vertex at a time. Its first derivative is $-p_0$. Thus, up to the common normalization of $m$, the exact density in $ds\,dt$ is
$$
  \frac{(c_0)_+(c_n)_+}{\ell_{n-1}}\prod_{j=1}^{n-1} w_j,
       \qquad w_j=\frac{c_j}{\ell_{j-1}D_j}.                      \tag{3}
$$
No folding multiplicity is missing since an initial collision determines its itinerary and endpoint. Invisible data get zero weight. The terminal observable uses the reflected outgoing collision state.

On a bi-infinite path take the unique bounded past solution of (2) in $[2/a,2/a+C]$. Its recurrence contracts by $O(a^2)$. Together with (1) this gives a Hölder potential $\phi=\log w_1$ on the two-sided path space with exponential variations. Indeed the length and cosine inputs have exponential variations, and convoluting with a geometric contraction still gives exponential variations, weakening the exponent if needed. Constants in what follows may depend on the fixed table. The pressure $\lambda_C$ is the exponential of pressure restricted to paths in $C$. In particular $0<\lambda_C<1$ for small $a$, since $w_j\le C a$ with a fixed finite alphabet.

## 4. Removing the two boundaries

Extend each finite word by fixed admissible past and future tails chosen according to the two end labels, respectively. Write $\sigma$ for shift. We give details because neither a bounded distortion comparison nor an escape exponent alone implies a limiting distribution.

The weight after integration against endpoint tests $f,g$ has the form
$$
 e^{S_n\psi(x)}
 \left[L_f(x)\,R_g(\overleftarrow{x_n})+o(1)\right].              \tag{4}
$$
Here $x$ is the forward sequence starting at 0 with the chosen continuation, $\overleftarrow{x_n}$ is the backward sequence from $n$ with the chosen past, and $\psi$ depends only on forward symbols. The error is uniform over words for fixed continuous tests. The positive linear boundary maps are continuous-function valued, $L_1,R_1$ are bounded above and below by positive constants, and multiplying a test by a disk indicator simply restricts the corresponding boundary label.

To see this, first work with $\phi$ and divide (3) by $\exp S_n\phi$, which uses $w_1,\ldots,w_n$ of the extension. The log corrections of the interior factors are bounded by
$C(\tau^{j-1}+\tau^{n-1-j})$ for some $\tau<1$, by (1)–(2). For $j\le n/2$ replace the finite orbit and pivots by those on the right-infinite chain starting at $q_0$, with the same omitted first subtraction. The change in the sum is $O(n\tau^{n/2-1})$. For $j>n/2$ use the left-infinite chain ending at $q_n$ with pivots from the infinite past. The same estimate follows from the geometric contraction, enlarging $\tau$ if needed. Complete both sums to their respective infinite boundary corrections with exponentially small tails (the terminal one starts one edge back). The missing divisor $w_n$ of the extension is strictly positive and belongs to the right boundary. The length denominator and endpoint cosines and velocities converge to the respective half-chain quantities with uniform errors. Use positive parts outside visibility, evaluating endpoint tests by tangential coordinates, so no logarithm of a grazing cosine is taken. This gives a product of two continuous factors up to uniform additive error before integration. Uniform convergence of the sums gives continuity. Each facing arc has positive length with cosine bounded below there, uniformly in the word.

Finally replace $\phi$ by a Hölder future potential. For a two-sided path $z$ let $\bar z$ have the same future and the selected past for its first symbol. Put
$$
 U(z)=\sum_{j\ge0}(\phi(\sigma^j z)-\phi(\sigma^j\bar z)),
 \qquad \psi=\phi-U+U\circ\sigma .
$$
The sum has exponentially small tails. Splitting halfway through any common central block proves Hölder regularity. Subtracting the series on two paths sharing the future proves $\psi$ depends only on that future. Absorb $e^{U(z)}$ on the left and $e^{-U(\sigma^nz)}$ on the right using the selected extensions. Integrating in $s,t$ proves (4). The common volume normalization may be put into $L$.

## 5. Leading channels and the disk test

On forward paths put
$$
  \mathcal L F(x)=\sum_{\sigma y=x}e^{\psi(y)}F(y),\qquad B=(\mathcal L/\lambda)^p.
$$
We work with continuous functions in sup norm. Label blocks by the cyclic classes of each strongly connected component. The matrix of $B$ is triangular in a topological ordering, with propagation from predecessors to successors. A diagonal block only prepends internal paths. A critical class is one in a critical component.

**Diagonal blocks.** A diagonal block for $C$, divided by $(\lambda_C/\lambda)^p$, has uniformly bounded powers converging strongly to a rank-one positive projection $h_i\ell_i$, indexed by its class $i$, with $h_i$ strictly positive, $\ell_i$ supported on the internal paths, $\ell_i(h_i)=1$. On paths staying in $C$ forever this is the mixing finite-shift Ruelle theorem for the $p$-step shift with the summed Hölder potential (recode in $p$-blocks, see [Theorem A.6](https://arxiv.org/abs/1709.07287)). To spell out the mixing specialization, conjugate by the positive Hölder eigenfunction and divide by its eigenvalue. The resulting averaging operator is power bounded on continuous functions. A unit-modulus eigenfunction attains its maximum modulus, which propagates to the dense set of all predecessors by equality in the triangle inequality. Consequently on every predecessor edge the eigenfunction changes by the same phase. Coprime periods force phase one and the function is constant. Power boundedness excludes Jordan growth. Alternatively the averages converge on Hölder tests directly by equicontinuity (summable variations of normalized weights give a common Hölder bound for all powers). For a real test their maxima decrease and minima increase. Any uniform limit of a subsequence must keep these extrema under each further iterate. If its oscillation were positive, a cylinder on which it stays below the maximum could precede every tail at a single sufficiently large time by mixing, with probability bounded below. This contradicts preservation of the maximum. The eigenprobability fixes the limiting constant. Uniform density gives the same assertion on continuous tests. The eigenvalue is $\lambda_C^p$ before scaling, by the pressure of the period decomposition. The following argument deals with all paths beginning in the class, including those that later leave.

For any such tail, replace it by an internal tail with the same first symbol. The prepended internal words are identical and their weights comparable by summable variations. Thus normalized powers on the larger space are uniformly bounded, and their values on 1 are bounded below uniformly. On functions vanishing on internal paths the powers tend uniformly to zero since the arguments agree with internal paths for at least the number of prepended symbols. To see convergence on a lift of the internal eigenfunction, extend it by splicing in a fixed internal continuation at the first exit (retain all symbols up to that exit). This extension is Hölder. Its image under the normalized block minus itself vanishes on internal paths and is Hölder. The normalized iterates of this difference are exponentially summable by the same prefix argument. Telescoping proves convergence for the lift. For an arbitrary continuous input subtract the lift times its internal eigenfunctional. After a large fixed number of iterates the restriction is uniformly small. Extend that restriction by the same splicing with unchanged sup norm. The remainder vanishes on internal paths. The uniform power bound and then smallness prove the result. Strict positivity follows by applying this to 1.

**Triangular powers.** For a critical class $a$ which can begin a path with $k$ critical classes, there is no earlier critical predecessor. Define a positive scalar functional $F_a$ on inputs by feeding this class from all subcritical predecessors by the resolvent at 1, then applying $\ell_a$. Explicitly use
$$
 F_a(v)=\ell_a(v_a+B_{aS}(I-B_{SS})^{-1}v_S)
$$
where $S$ is the union of all subcritical classes. For a last critical class $b$ of such a path define a vector $H_b$ equal to $h_b$ there, zero on other critical classes, and $(I-B_{SS})^{-1}B_{Sb}h_b$ on $S$. These resolvents converge by the exponential bounds and finite triangular structure. For distinct consecutive critical classes $i,j$ use the scalar link
$$
     \ell_j\big[(B_{ji}+B_{jS}(I-B_{SS})^{-1}B_{Si})h_i\big].
$$
It is strictly positive if the link exists, since a legal prepended path works for every continuation with its specified terminal label, and the internal eigenmeasure has full support.

Let $D_{ba}$ sum the products of links over length-$k$ critical lists with first and last classes $a,b$ (empty product 1). Then
$$
 \lim_{m\to\infty}m^{1-k} B^m v
   =\frac1{(k-1)!}\sum_{a,b} H_b D_{ba} F_a(v).                  \tag{5}
$$
Indeed expand powers by the finite lists of distinct visited blocks. Fix the intervening transitions and all subcritical residence times. With $j$ critical blocks the remaining time has $\binom{m-O(1)+j-1}{j-1}$ weak compositions for $j>0$. Terms with any bounded critical residence time have vanishing relative count for $j>1$, and for $j=1$ the sole residence diverges. Replace the large critical powers by the projections. Strong convergence suffices by telescoping from the input side, since there are finitely many fixed factors and uniform power bounds. Subcritical times are dominated after scaling by summable products of geometric bounds. Lists with no critical visits decay exponentially. Summing gives (5) and a uniform bound on the scaled powers. The maximum $k$ is unchanged by sampling every $p$ steps. Any component path can be lengthened by full cycles in each critical component so a sample sees each, and each sampled path expands to a legal path.

For $n=mp+r$ apply $(\mathcal L/\lambda)^r$ on the left of (5), including the constant $p^{1-k}$ for conversion to $n$. This operator sends each $H_b$ to a positive multiple of the corresponding shifted last class vector. In fact it commutes with $B$, its image on critical blocks is supported on the single shifted class (there are no critical successors), and the remaining eigenvector coordinates are uniquely determined by the subcritical resolvent. Shifted terminal classes are again possible last classes by shifting paths with sufficiently extended first and last residences. Thus the limit operator is
$$
  A_r=\sum_{b,a} H_b D^{(r)}_{ba} F_a                             \tag{6}
$$
with nonnegative coefficients, at least one positive per residue. They arise by positive rescaling and permutation of the rows in (5), and a common constant.

**Returning to the endpoints.** The sum of $e^{S_n\psi}$ over words equals the sum of $(\mathcal L^n 1)(x^i)$ over the chosen terminal tails $x^i$ starting at disk $i$. Hence the uniform error in (4) is harmless at scale $n^{k-1}\lambda^n$. To insert $R_g$, approximate it uniformly by functions of the last $l+1$ symbols, with $l$ a multiple of $p$. For any fixed suffix $z_0,\ldots,z_l$, use the forward tail $x$ given by this suffix with the selected continuation. The sum restricted to this suffix, before inserting the right factor, is
$$
             e^{S_l\psi(x)}(\mathcal L^{n-l}L_f)(x).
$$
Consequently each $H_b$ in (6) is evaluated against the suffix weights $\lambda^{-l}e^{S_l\psi(x)}H_b(x)$. These positive weights are consistent as $l$ grows by $p$ because $BH_b=H_b$. Their fixed total is $\sum_i H_b(x^i)>0$. Integrating $R_g$ against this finite past measure defines a functional $G_b(g)$ independent of $r$. Uniform approximation proves
$$
 K_r(f,g)=\lim_{n\equiv r}\frac{B_n(f,g)}{n^{k-1}\lambda^n}
      =\sum_{b,a} G_b(g) D^{(r)}_{ba} F_a(L_f).                   \tag{7}
$$
Both endpoint factors for 1 are strictly positive. The limits of the normalized laws on each residue are given by (7) divided by $K_r(f,1)$ when positive. A smooth density positive at any strictly visible start point of an internal future in a first class has access, by support and continuity. The same holds along a finite admissible entrance from subcritical disks into such a future. Indeed extend the entrance along the internal path to a sampling time, then use the corresponding term of the positive resolvent feeding the first class. Conversely nonzero first amplitude requires positivity on one of those arcs since it is a sum of these integrals. This is the stable-set meaning of access here. More generally the exact leading access test is a nonzero $F_a(L_f)$ for some active first class, because every nonzero column remains active in every residue.

Restrict (7) to disk tests. On the critical starting classes the matrix of $F_a(L_{1_i})$ has full row rank by disjoint labels and positivity on its own class. Likewise $G_b(1_j)$ has full column rank on critical ending classes. Both matrices are independent of $r$. Therefore concatenating the disk matrices preserves exactly the rank of the concatenated coefficient matrices. A common one-dimensional range gives product kernels with common terminal factor for **all** continuous tests. Conversely any common terminal law for all positive smooth preparations forces that rank by Section 1. In particular nonproportional disk columns can be detected by strictly positive smooth preparations by adding small positive backgrounds. This proves the test.

There is a useful distinction between a common law and one governing communicating component. In the graph family the possible last critical components of maximal lists are precisely those with positive visible terminal mass on their own critical disks for a strictly positive start, taking the union over residues. This follows from (6)–(7) and the disjoint critical labels. They are also the possible components of the remote terminal past: after leaving a last class, the mass of paths spending at least $l$ sampled steps in downstream subcritical classes is bounded by a constant times the tail of the convergent subcritical resolvent series. Thus a single component governs the common leading law precisely when the rank test holds and this list of last components is a singleton. Rank one by itself could describe a fixed mixture after branching. If the unique last component is primitive it has one cyclic class, making the rank test automatic.

## 6. Conditional invariance and examples

The terminal factors in (7) integrate arclength densities on the last disk over half-infinite pasts. On each such arc the incoming angle in fixed coordinates has Lipschitz constant $O(a)$ in the terminal polar angle by Section 3. The reflected angle is twice the normal angle minus the incoming angle plus a constant. Directions tangent from the terminal point to another small disk on the short lift have Lipschitz constant $O(a)$ in the polar angle, since the centers stay separated. Thus equality of the reflected angle to any such tangent occurs on an arclength null set (use angular lifts and strict relative rotation). Grazing on the terminal disk also has zero weight. These are all possible discontinuities of the killed short-flight step on these arcs. Consequently if the rank is one, passing to the next step in the unnormalized measures gives
$$
      P\rho=\lambda\, K_{r+1}(1,1)/K_r(1,1)\ \rho .
$$
The multiplier is independent of $r$. Multiplying around a period shows it equals $\lambda>0$. If killing is counted also on the last recorded collision, the corresponding common law is $1_O\rho/\lambda$. Conversely a common after-killing law implies a common before-killing law in this family by propagation one step. Indeed every before-killing residue law gives zero boundary mass by the same arc argument, and the next survival ratio is positive by (7). Each after-killing residue limit is its restriction and pushes forward continuously in this limit.

The trapped dynamics on the short flights is exactly the two-sided graph shift by contraction and separation. In particular its communicating pieces are the cyclic strongly connected components, with possible connecting orbits. Here are explicit choices. Use a complete directed triangle without loops for a primitive component (cycles of lengths two and three). Two copies can be translated copies of the same small triangle in the free ball, choosing a generic translation avoiding the finitely many collinearities. Identical internal flight lengths and reflection geometry give identical pressure. Other disks cannot interfere with these flights.

1. Keep just one triangle. There is one channel, so convergence holds for all leading preparations.
2. Keep two such copies with no connections. There are two independent leading channels and survival scale $\lambda^n$. Even strictly positive smooth densities constant with different values on the two copies give different limiting mixtures. Each copy alone has a limiting law. The mixture weights are proportional to the two initial channel amplitudes times their terminal masses in (7).
3. Add just one directed flight from the first copy to the second. Internal pressures do not change. Now $k=2$, with unique first and last components. The survival scale becomes $n\lambda^n$ and the limiting law for leading preparations is common on the second copy. A preparation supported just on that copy and positive there still has the same limit by the single-copy argument, although it misses the polynomial enhancement.
4. Keep both directions of every edge between two groups of two disks and no within-group edges. The trapped shift is irreducible of period two. A preparation on one group alternates ending groups forever. Even for positive preparations the two starting groups give independent columns in a fixed residue, so communication by itself does not ensure a common limit.

## Relation to previous work

For the small-versus-large hole distinction see [Demers and Liverani, Section 5.6.1](https://arxiv.org/abs/2606.10155). The question is motivated by [Altmann, Portela and Tél](https://arxiv.org/abs/1208.0254). Small-hole results such as [Demers, Theorem 2.4](https://faculty.fairfield.edu/mdemers/research/2013.06.28.IH.holes.3.pdf) concern a different geometric regime. The use of Ruelle operators on primitive shifts is classical, see [Theorem A.6 here](https://arxiv.org/abs/1709.07287). The contribution here is the passage from real collision volume with free endpoints to the channel formula and the exact reduction to observed disk pairs, including one-way ties and phases. The geometry is sufficient, not asserted necessary. For general holes Section 1 is a statistical characterization. The finite disk reduction and pressure rule are only proved for Section 2. There is no claim of uniqueness among all singular conditionally invariant measures.
