# The same magnetization estimators at both temperatures

Part of [the proposed proof](proof.md). References are in [sources.md](sources.md). Everything in this part takes place in a square of side \(b\). Use \(N\) interior sites along each side, \(N\delta\to b\), and exterior vertices pinned plus, as in Feng. Extend by plus where needed to draw closed dual contours. Rescale lengths in the square to unit order when discussing grids. The dimensionless temperature offsets are \(m=\lambda N\delta\). All estimates below are uniform for \(|m|\le m_*\) for some \(m_*>0\).

## G1. A discrete grid record is a pinning

In both directions take dyadic lines with a fixed generic shift, clipped to the square. At level \(j\) let \(h=2^{-j}\), round each line to the nearest row or column with a consistent tie rule, and join the grid paths to the fixed exterior. Use all these rows and columns. This makes nested grids, with cells of diameter \(O(hN+1)\) in lattice units. Stop at the first level with \(hN\le 1/2\), when every site is read. The grids can be aligned in a fixed physical square, using a harmless change in the stopping constant for rounding the side. We include the square boundary in the geometric grid.

The record \(G_j\) contains the complete resolved loops crossing at least one grid bond. Let \(P\) consist of grid sites, endpoints of the bonds crossed by these loops, and the additional sites described next. Exterior spins are always treated as fixed. Neither the sign of a grid site nor the rule for a turn is extra randomness.

1. Grid spins are read by parity from the exterior. Starting at a crossed grid bond, the endpoint signs propagate along a loop. At a straight passage the two other face edges are not walls, because a four-wall face is always turned. At a corner the shared vertex and its two neighbors on the face are determined by the two wall bonds.
2. If this shared vertex is minus, the opposite vertex on the face is unrestricted by this passage. Either value gives the same turn, including the four-wall resolution. If the shared vertex is plus, the opposite vertex must be minus. Include that opposite vertex among the pins. Failing to include it would change the conditional law. Do this for every visited turn, taking unions, including when a face is visited twice.
3. Any assignment agreeing with these pins gives the same observed record. It has the same grid crossings, and at each step the required continuation is forced by the local rules just listed. In particular no unobserved extra loop can cross the grid. The converse follows from spin propagation. All added sites are within two lattice spacings of the geometric observation.

For clarity, the signs of the pins agree with the parity configuration formed from just the recorded loops. To see this, retain just their dual edges. The subgraph is even, so it specifies spins by crossing parity from the exterior. It gives the correct grid values. Propagate from each grid crossing along the loop using the shared vertex at a turn and using the two uncrossed bonds at a straight passage. At a turn around plus there cannot be a second passage, so the opposite pin has the required sign as well. This proves the assertion without assigning signs to unrecorded interiors.

No retained dual edge separates a free site from another site, since both its neighboring sites would be pinned. Thus all neighbors of a connected remaining component that are pinned have the same sign, prescribed by that parity. The components are independent Ising domains with constant exterior sign, at the actual inverse temperature. They have diameter \(O(hN+1)\). The pins are nearest-neighbor connected to the grid and the exterior, including the extra opposite pins. The remaining components are simply connected in the lattice-domain sense. For instance the complement of any such component is connected to the exterior by nearest-neighbor paths, since each other component adjoins the pinned set. One may use the union of the open site cells with shared sides filled in, taking the interior of the closed-cell union. Diagonal pinches are not passages. The records are nested as sigma-fields, since coarser grid lines are retained.

## G2. A polynomial second-moment cost

Denote by \(P_t\) the square spin law at \(\beta_c+t/N\). Let \(R_t\) be the density on this one record relative to \(P_0\). There exist finite constants \(C,K\), independent of \(j,N\) and \(m\) in the small window, such that
\[
 \mathbb E_0 R_m^2\le C h^{-K m^2}. \tag{G2}
\]
The level index on \(R\) is suppressed. This includes the last, fully revealed level.

For a possible record \(g\) define \(F(\beta)=\log P_\beta(G_j=g)\) using inverse temperature itself in this formula. Let \(H\) be the sum of spin products over bonds having at least one interior endpoint. Differentiating finite partition functions twice gives
\[
 -F''(\beta)={\rm Var}_\beta H-{\rm Var}_\beta(H\mid g).
\]
For an edge \(e\), let \(d_e\ge1\) be the distance in lattice units to the pins or exterior, floored below by one. Write \(L_e=\log_+(N/d_e)\). Uniformly between offsets zero and \(2m\) we have
\[
 -F''(\beta)\le C N^2+C\sum_e L_e. \tag{G3}
\]

Here are details of the use of Feng's inputs. With \(\epsilon_e=\sigma_x\sigma_y\) on a bond let \(\chi_\beta(e,R)\) be the sum of infinite-plane truncated energy correlations with \(e\) out to distance \(R\). Feng Theorem 6.1 gives the square plus upper bound by \(\sum_e\chi_\beta(e,1\vee{\rm dist}(e,S^c)/3)+CN^2\), with lattice distances. In a component with minus sign flip all spins including its constant neighbors. Every nonconstant bond energy stays the same. Covariances of bond energies within a component are nonnegative by the Griffiths inequalities, different components are independent and pinned-pinned energies are constant. For \(d_e\ge 16\), keep just the terms with \(|e-f|\le\lfloor d_e/4\rfloor\) in the conditional variance row. The whole doubled ball lies in the remaining domain. Feng Theorem 5.11 bounds this row from below by the corresponding plane sum minus a uniform constant. There is no boundary smoothness hypothesis here. For the other rows use zero. The plane energy covariance is at most \(C/(1+|e-f|)^2\) at the relevant distances (also follows from the two-box argument of [pairs.md](pairs.md) for single bonds). Summing the omitted annuli costs at most \(C(1+L_e)\) per row. This proves (G3). The one-interface slit geometry and disorder partition-function estimates are not needed.

The finite second difference gives
\[
 R_m(g)^2/R_{2m}(g)
 \le \exp\{C m^2(1+|\mathcal E|^{-1}\textstyle\sum_{e\in\mathcal E} L_e)\},
\]
where \(\mathcal E\) is the bond set of cardinality comparable to \(N^2\). Indeed the logarithm is \(2F(\beta_c+m/N)-F(\beta_c)-F(\beta_c+2m/N)\), with nonnegative triangular kernel for \(-F''\) of mass \((m/N)^2\), also for negative \(m\).

For a uniform independent bond \(e\) the following tail bound holds under \(P_{2m}\) for \(1\le u\le hN\),
\[
 \Pr(d_e\le u)\le C(u/(hN))^\alpha \tag{G4}
\]
for some absolute \(\alpha>0\). The fraction within \(O(\sqrt{u hN})\) of a grid line or the exterior is at most \(C\sqrt{u/(hN)}\). Else a nearby pin implies a wall from distance \(O(u)\) to distance of order \(\sqrt{u hN}\). An open FK circuit about the bond in any intervening annulus blocks this wall. Apply RSW with arbitrary exterior FK wirings successively in disjoint annuli, giving the other power bound. Constants cover bounded ratios. Thus for \(0\le s\le\alpha/2\), \(\mathbb E \exp(s L_e)\le C h^{-s}\), also when \(hN<1\). Jensen's inequality averages the exponential over bonds. Integrating the second-difference estimate against \(P_0\) with weight \(R_{2m}\) therefore proves (G2) for \(K m_*^2<\alpha/2\), after fixing the constants in a larger fixed window.

## G3. Telescoping to the actual spins

Let \(H_{\delta,j}(f)=\mathbb E_0[M_\delta(f)\mid G_j]\) be the **critical** conditional mean even when evaluated on thermal data. At criticality
\[
 \|M_\delta(f)-H_{\delta,j}(f)\|_{2,0}^2\le C_{b,f} h^{7/4}. \tag{G5}
\]
Indeed condition on the pins. For each component the spin covariance is nonnegative and at most the critical plane zero-field two-point function. To see the upper bound, flip to plus and use GHS to decrease truncated correlations upon adding nonnegative boundary fields, then Griffiths monotonicity for the zero-field free subgraph. Sum \(C(1+|x-y|)^{-1/4}\) over pairs at separation \(O(1+hN)\), using at most \(N^2\) first sites and the normalization \(\delta^{15/4}\). This gives (G5) up to the last step, where the error is zero.

The difference of consecutive estimators is measurable on the finer record and has critical second norm \(\le C_{b,f} h^{7/8}\) by orthogonal projection. By (G2) and Cauchy-Schwarz its thermal first norm is at most \(C_{b,f}h^{7/8-Km_*^2/2}\). Decrease \(m_*\) so \(\rho=7/8-Km_*^2/2>0\). Summing to the last level, where the estimator equals the actual mass for every configuration, proves at both temperatures
\[
 \mathbb E|M_\delta(f)-H_{\delta,j}(f)|\le C_{b,f} 2^{-\rho j}. \tag{G6}
\]
No comparison of two infinite-dimensional spin laws and no assumed thermal one-point convergence on cut domains is used.

## G4. Identification at each fixed level

This is the grid construction of Cahen–Garban–Sepúlveda adapted to the square lattice. We spell out the needed modifications. Work first at criticality in the plus square. The spin loops converge to nested \({\rm CLE}_3\). Pick the shifts outside null sets for the limiting loops at all levels. Each coordinate on a parametrized loop has at most countably many local extremum values, as seen by taking maxima and minima on rational subintervals. Every hit on one of the lines then reaches both sides. Nontrivial critical loops avoid the exterior boundary. Under almost sure matching convergence the fixed-level record converges to the subcollection \(\Gamma_j\) hitting the grid. Indeed the assertion holds on every positive diameter window off atoms by persistence of crossing or positive distance from the grid. Smaller selected loops stay in a vanishing neighborhood of the grid. The scaled pinned set therefore converges in Hausdorff distance to the grid, square boundary and traces of \(\Gamma_j\), denoted \(K_j\).

For \(x\notin K_j\), denote by \(D_j(x)\) its remaining component and by \(n_j(x)\) the number of enclosing recorded loops. In physical coordinates the limiting estimator is
\[
 H_j(f)=c_\square\int_{S\setminus K_j} f(x)(-1)^{n_j(x)}
         {\rm rad}(x,D_j(x))^{-1/8}\,d^2x . \tag{G1}
\]
Here \(c_\square\) is the fixed lattice constant in the plus one-point theorem with conformal radius, including the mesh convention. Its value need not be computed. Parities converge off \(K_j\) by stability of winding mod two and because only loops with diameter bounded away from zero can contribute there. The connected closed set \(K_j\) includes the boundary, so its complementary domains in the square are simply connected. The discrete components about \(x\) converge in kernel sense. Each compact connected neighborhood linked to \(x\) in \(D_j(x)\) has positive clearance and is eventually inside the discrete domain by lattice path approximation. No point of \(K_j\) can lie in the kernel by the approaching deleted sites. This also excludes any larger connected kernel. Apply the critical plus one-point convergence theorem in the Carathéodory topology and the sign from G1. This gives convergence of the integrands represented by site cells away from \(K_j\). The bound on the rescaled absolute conditional mean there is \(C(\delta+\mathrm{dist}(x,P_{\rm scaled}))^{-1/8}\) by comparison with an inscribed plus square. It holds on the pinned cells too, up to a constant.

Here is the uniform integrability at the deleted set. On a fixed compact subset of the square, for \(\delta\le u\ll1\) in physical units, the expected area within \(u\) of the pins is \(O_j(u^{1/4})\). Within distance \(O(\sqrt u)\) of the grid use the deterministic area estimate. Farther away, a selected wall coming within \(O(u)\) has to reach distance of order \(\sqrt u\). Following its sides yields two opposite-color arms, one nearest-neighbor minus and one plus with diagonal steps allowed. In particular at a four-wall turn the minus side stays at the same site. A turn around plus joins its two neighboring minuses through the forced opposite minus. Loops or repeated vertices in the arm paths may be erased. The critical two-arm upper bound with exponent \(1/2<5/8\) gives \(O((u/\sqrt u)^{1/2})\).

For the precise arm input use Köhler-Schindler–Lehmkuehler, Theorems 1.1, 1.3 and 3.11 with \(q=2\), equal color probabilities and colors assigned so the minus path is strong. The finite-domain upper bound follows by restricting to an annulus buffered inside the square. Two color arms there imply two almost-arms in the sense of their Section 3, by allowing initial and final stretches of FK clusters meeting the annulus boundaries to be uncolored. Trim to the last cluster touching the inner boundary before continuing to the first one touching the outer boundary, using open paths within the end clusters. A single spanning cluster on one arm needs no color constraint. The cluster families on the two arms are disjoint because their original colors differ. Only bonds and colors of internally confined clusters are needed to test the almost-arm event. Its probability is bounded by a constant times the plane probability by FK ratio mixing in a buffered box and independent fair colors on the internal clusters. This is the same boundary reduction as in their proof of Proposition 3.17. In the plane the almost-arm probability is comparable to the arm probability by Theorem 3.11, also for strong arms by Remark 3.13. Its exponent is \(5/8+o(1)\) as the ratio of radii diverges. Adjusting the radii by constant factors covers lattice rounding and the shortest inner scales.

Summing the area estimate times the one-point bound over dyadic distance bands up to a cutoff \(u\) costs \(O_j(u^{1/8})\), including the last pinned cells. The same area estimate for the limit follows by Hausdorff convergence with a slightly enlarged radius. In particular \(K_j\) has zero area in the interior. Thus cutting off and then removing the cutoff proves critical joint convergence of the record and its estimator to the graph (G1). The graph is measurable, for instance via component exhaustion by finite unions of rational boxes, conformal radius by kernel convergence and the winding test away from the closed set.

At either temperature the joint variables at finitely many fixed levels are measurable with respect to the finest of these records. The bounded second moment (G2) transfers tightness and absolute continuity of subsequential limits relative to the corresponding critical limit. For example the Cauchy-Schwarz bound on bounded continuous functions passes to the limit and gives an \(L^2\) density. Thus the graph (G1) and the regularity properties of the selected loops hold under the thermal limit too. This argument uses only fixed-level graph convergence. Convergence of the estimator as a pointwise continuous function on the entire loop space is not required.

Finally (G6) gives tightness of each mass by approximation at a fixed level. Pass to countably many levels and tests by tightness in the product. In any such joint limit the same first-norm error bound follows by lower semicontinuity. The errors are summable in \(j\), proving (1) in [proof.md](proof.md) simultaneously on the countable list.
