# YM-D8. An absolute scalar output for a Ward tensor insertion

**Conditional partial result for PC-141.** We compare individual separated coefficients of two prescriptions. The assumptions on the matched Wilson hierarchy and the independent conventional perturbative inputs are listed separately. Nothing here establishes the existence of that hierarchy or a mass gap.

## The observable and result

Use the canonical ordered curvature square $S=F^a_{ij}F^a_{ij}$ and the translation-normalized stress $T$. For a dimensionless nonzero separation $w$ let $n=w/|w|$. In the ordinary OPE of $T_{ij}(w)S(0)$ at zero, retain the homogeneous weight-four part of the Ward insertion and project the output at cutoff four onto $S$ by averaging signed coordinate permutations. Call this coefficient $C_{ij}(w;u)$, with $u=g_X(r)$, $\Omega=2\pi^2$ and $b=11 C_{\mathfrak g}/(48\pi^2)$. Here $r$ is the common short distance unit. The physical stress is represented by a coupling-dependent series in X.

**Theorem.** Under the one-refinement hypotheses of sections 1 and 3, for each fixed admitted group and separated compact $K$,
$$
 C_{ij}(w;u)=\frac{4(4-2b u^2)}{3\Omega |w|^4}
 \left(n_i n_j-\frac{\delta_{ij}}4\right)+O_K(u^3),
 \qquad
 \sum_i C_{ii}(w;u)=-\frac{4b^2 u^4}{\Omega |w|^4}+O_K(u^5).
$$
In particular at unit separation the absolute one-loop radial correction is $-b/\pi^2$ times $u^2$. The trace vanishes through degree three and its first nonzero coefficient is $-2 b^2/\pi^2$ times $u^4$. Both refer to the **scalar field output**, with the identity projected away. There is also a relative two-point check for the connected scalar moment $G$,
$$
 |w|^8 G(w,0)/G(e,0)=1+4b u^2\log |w|+O_K(u^3),\qquad |e|=1 .
$$
For the formal radial coefficient $p=\Omega C_{nn}(e;u)$, with $n=e$, and length generator $B_{\rm len}$ defined from the physical trace pair, the exact formal identity is
$$
 \Omega\sum_i C_{ii}(e;u)= B_{\rm len}(u)\,\partial_u p(u).
$$
This also fixes the radial order-four shape logarithm. The displayed first corrections agree with the independent conventional reading under the inputs of section 5. Agreement for this transported, projected product is weaker than agreement for every raw stress coordinate or for the full product.

## Proof guide

1. [Common frame and free tests](1-inputs.md). Two physical trace insertions cancel the unknown normalization. The free three-scalar triangle vanishes, so the normalized stress correlator has zero trace through degree two.
2. [Scale steps and flux](2-flux.md). Recover the scalar shape derivative without differentiating a measured asymptotic. The two inner fluxes are equal and the outer one vanishes coefficientwise by the ordinary exterior estimate.
3. [Product extraction](3-product.md). Average the spectator to project onto a single output line. Polynomial uniqueness gives the actual finite reader at zero log parameter. The first part of this section supplies the exterior estimate used in section 2 independently of that flux calculation.
4. [Trace and scale identity](4-trace.md). Compare the joint change of scale with the annulus at fixed spectator. This yields the first trace coefficient and a formal recursion.
5. [Conventional comparison](5-comparison.md). Compare with pure-gauge Landau-gauge modified minimal subtraction. Track the input leg, inverse output leg and position-scheme coupling conversion.

See [audit and scope](audit.md) for the comparison with earlier submissions, failure modes and limitations. No coincident contact statement is made. The absolute order-six term of the earlier stress packet and the general YM-D8 comparison remain open here.
