# A loop of driven arrays without chiral symmetry

Keep the line geometry and power convention of [the main theorem](proof.md). This independent result allows a broader symmetry class in exchange for a setting $\theta\in\mathbb R/(2\pi\mathbb Z)$ and smooth gates. The setting is held fixed during a cycle. The gates within a cycle change the field, and the same cycle is then repeated. The target is return up to a prescribed complex phase $\zeta$ of modulus one.

## Bulk definition and conclusion

Take a fixed finite number of layers. Each consists of disjoint bounded-size local gates of uniformly bounded range. The gates vanish at zero, preserve power, commute with a common phase, and are smooth as real maps in the amplitude variables and the setting, with uniform derivative bounds of all orders on bounded balls. Their derivatives at zero are unitary. Require the **linearized** loop of each gate to contract in its finite-dimensional unitary group. For instance this holds for a loop of finite-time linear Hamiltonian evolutions by scaling the generator, or for determinant-one loops. Specify the layers as part of the bulk.

Use whole-line bulk drives on both sides, and join with finitely many altered gates at the wall. The one-sided problem is obtained by deleting the other half. Denote a full cycle by $\Phi_\theta$, and let $V_\theta=D\Phi_\theta(0)$. Require for both infinite bulks that $V_\theta-\zeta$ be invertible at every setting, and that for the joined drive
$$
 B_{\theta,t}(x)=\bar\zeta\,\Phi_\theta(tx)/t-x,\qquad
 B_{\theta,0}(x)=(\bar\zeta V_\theta-I)x
$$
obey (3) of the main theorem uniformly in $\theta$. Again it suffices to check the nonlinear bound on each whole-line bulk. The window certificate applies. A gate's nonlinearity can have arbitrarily large derivative at nonzero amplitude.

For a bulk $D$ delete gates meeting both sides of a cut. On the right half, compute the **counterclockwise spectral flow** of its linearized product through $\zeta$ as $\theta$ runs around the circle. Denote this integer by $J(D,\zeta)$. This prescription uses only bulk layers with a canonical trial cut. The protected signed count of setting-ray pairs solving
$$
         \Phi_\theta(t x)=\zeta t x,\qquad \|x\|=1
$$
at each prescribed $0<t\le R$ is
$$
                  J(D_+,\zeta)-J(D_-,\zeta).                    \tag{7}
$$
For a right half-line omit the second term. A nonzero integer forces a solution, even for degenerate or nonisolated crossings. At transverse zeros the number of pairs is at least its absolute value. There is no assertion of existence at each fixed setting. The modes decay exponentially by Section 4 of the main theorem, now applying the inequality directly to true zeros with $G_n$ replaced by $B_{\theta,t}$. The integer is a low-power index continued through the nonlinear exterior gap. It need not classify phases separated by loss of that gap.

## 1. Linear cut and its signs

The cut linear product differs from the whole-line product by finite rank. Thus the cut products have only discrete finite multiplicities near $\zeta$. More precisely they are unitary, and Fredholmness at $\zeta$ follows for their direct sum by compact perturbation of an invertible. On a short parameter interval choose an arc from $\zeta$ to a nearby counterclockwise endpoint avoiding all spectra at that endpoint and with finite-rank arc projection. Count the change in rank of the half-open arc including $\zeta$. Add these changes on a subdivision. Different choices give the same sum since the projection between two usable endpoints has constant rank on the common interval. Subdivide a homotopy square into such small rectangles. Interior edges cancel, proving homotopy invariance. The construction is additive on direct sums.

Deleting any finite set of gates is a homotopy of the linearized loops through compact changes since the individual loops contract. Hence the two half flows sum to zero for one bulk. Moving a cut any finite distance changes the answer only by the flow of a finite chain with contractible product, which is zero. Joining two half drives by any permitted core gives (7) at zero amplitude. An arbitrary winding gate inserted at the cut would invalidate this argument.

## 2. A compact normalized return equation

For $x$ on the complex unit sphere, quotient by phase. Use the section
$$
   (\theta,[x],b)\longmapsto \bar\zeta\,\Phi_\theta(tx)/t-bx,
       \qquad 1/2<b<3/2,                                     \tag{8}
$$
in the bundle with representatives $(x,y)\sim(e^{i\alpha}x,e^{i\alpha}y)$. At zero amplitude use the derivative. Power conservation forces $b=1$ at a zero. The extra real coordinate is essential for an index-zero equation.

Smoothness on Hilbert space follows by Taylor expansion of each local rule: use one square-summable increment and bound the other factors by their supremum norms, then sum with bounded overlap. Normalization extends smoothly at $t=0$ by integrating the derivative along the segment. The joint zero set over $0\le t\le R$ is compact, since the uniform geometric tail bound and compactness in every finite core give subsequential norm convergence of unit representatives. The same holds under compact parameter deformations satisfying the same uniform hypotheses.

At a zero, horizontal tangent vectors to the ray are $v\perp_{\mathbb C}x$. Identify the real domain of the vertical derivative with the complex Hilbert space by
$$
          (\delta\theta,v,\delta b)\mapsto(-\delta b+i\delta\theta)x+v .
$$
In this identification the derivative is a compact real perturbation of the complex Fredholm operator $\bar\zeta V_\theta-I$ of index zero. The two real columns give finite rank. For the derivative in $v$, differences from the linearized finite-range coefficients tend to zero at infinity since $x$ does, so norm truncation gives compactness. The derivative of a choice of target frame multiplies the section value, zero here. For orientation use the complex determinant orientation of the reference operator, continued along the straight compact perturbation. This works for families: the determinant line is oriented for complex Fredholm operators by the complex orientations of kernel and cokernel, and that orientation extends over their compact-perturbation homotopy with contractible fibres. Multiplication by a phase changes both identifications by the same complex scalar. At an invertible derivative the comparison with the canonical orientation is a sign.

## 3. Why the signed count exists

Here are finite-dimensional reduction details. Around any zero, use a local phase chart and trivialize the target by the same choice of representative. The section is a smooth Hilbert-space map. Near the compact zero set at $b=1$ it remains Fredholm by openness. For example take $|b-1|$ below one quarter of the uniform essential gap, so the corresponding reference with $bI$ in place of $I$ is Fredholm. The same local derivative description applies in charts up to finite-rank terms from fixing the phase. Thus the orientation above extends near the zeros. Changes in phase charts contribute a finite-rank derivative term proportional to the value and agree in orientation at the zeros, hence agree in small neighborhoods by continuity. Equivalently use the horizontal connection of the unit sphere to differentiate sections. It gives the same derivatives at zeros and changes ordinary chart derivatives by finite rank.

Choose finitely many local target vectors spanning cokernels at zeros, multiply by smooth cutoff functions within their charts and extend by zero. Compactness allows finitely many such sections giving surjectivity of the derivative after their real coefficients are added as parameters. The spanning condition is open. For an amplitude interval include its endpoints and arrange surjectivity for the endpoint restrictions separately. Near the unperturbed compact zero set the universal zero set is then a smooth **finite-dimensional** manifold, with boundary for the two amplitudes. To justify compactness for small coefficients, take a relatively open neighborhood of the original zeros in this manifold with compact closure inside the reduction charts, using local compactness and a finite cover. On its relative boundary the parameter norm has a strictly positive minimum if the boundary is nonempty. Thus sufficiently small parameter slices in the neighborhood have no extra boundary there. This local argument defines the count without any global properness claim for a perturbed Hilbert map.

Use finite-dimensional Sard on the projection to the coefficients and on its amplitude endpoints. A small regular value gives a compact oriented one-dimensional manifold with endpoint slices. Their signed counts agree. For a single power the corresponding dimension is zero. Different choices give the same count by including both finite parameter lists and connecting regular slices by a transverse path in a small coefficient ball. In detail, add a small constant vector times a positive interior bump to a path fixed near the endpoints and apply Sard to that parameter. Regularity at the endpoints persists in the enlarged list. The compact-neighborhood argument works for the union, shrinking the endpoint slices when necessary by the same argument with one list. If an original slice is empty, its count is zero. A nonzero count therefore forces a physical zero. The construction uses smoothness, with no invertibility assumption on the physical nonlinear derivative.

## 4. Identification with spectral flow

At $t=0$ one can perturb the linear loop by arbitrarily small smooth finite-rank unitary changes so all encounters with $\zeta$ are simple transverse crossings. To justify this, locally isolate a finite spectral arc about the target and use smooth orthonormal frames for its projection. Multiplication by arbitrary small unitary matrices on this subspace gives all tangent directions of the corresponding finite unitary. Extend the perturbations by chart cutoffs in $\theta$ and take a finite cover of the crossing set. The stratum with target multiplicity $k$ has real codimension $k^2$ by choosing a complex $k$-plane and an unrestricted unitary on its complement avoiding the target. Submersivity persists for small parameters on smaller covered intervals. Finite-dimensional transversality (Sard on each stratum preimage) avoids $k\ge2$ and makes $k=1$ transverse. Away from the cover the original uniform gap persists. The linear homotopy through these changes has compact unit-eigenray zeros: locally their vectors lie in finite-dimensional spectral arcs with continuous projections, also at the endpoints. Hence the signed count just defined applies.

At a simple crossing with eigenvalue $\zeta e^{i\alpha(\theta)}$, the derivative on the orthogonal complement is complex invertible. Projecting the setting and radial columns onto the eigenline gives $-\delta b+i\alpha'(\theta)\delta\theta$, by differentiating the normalized unitary eigenvalue. The sign is exactly the counterclockwise crossing sign. This proves (7) by continuation. The gap and the deformability of the core gate loops specify the protection. Stability of a given trajectory against temporal perturbations is a separate question.
