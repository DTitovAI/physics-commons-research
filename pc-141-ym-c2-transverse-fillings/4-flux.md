# 4. A sufficient condition for an area exponent

This argument is separate from the unconditional estimate. Use exactly the setting and ordinary finite ratios of [YM-C4, part 1](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md), specialized to SU(2) with full-trace coefficient b. The transfer and free-limit facts needed below are recalled explicitly. The twist and charged trace method follows the periodic literature, in particular [Francescato, Appendix D, S1–S4](https://hexagonmath.org/pdf/2612.00919v2) which credits the two-source inequality to Sussman and Alpöge, Lemma 18.11, and [Francescato, section 5](https://hexagonmath.org/pdf/2612.03348v1). See also [Kanazawa, Theorem 1](https://arxiv.org/pdf/0808.3442) on vortex free energies. We derive the needed recurrence with finite ordinary trace errors and use elongated tori so no uniform comparison at all intermediate box shapes or separate twisted numerical input is needed.

## Hypothesis at one coupling

F denotes a free interval, P a circle, lengths counted in edges. Let $Z_A(t;\Sigma)$ be the usual partition function in direction A of length t over a two-dimensional transverse section $\Sigma$, with all included faces given full weight. Assume at some integer $s\ge3$
$$
 \max_{\Sigma}
 \left\{\frac{Z_F(s;\Sigma)Z_P(s;\Sigma)}{Z_F(2s;\Sigma)}-1\right\}
 \le \rho,\qquad 0<\rho\le1/25,\qquad q=24\rho .                 \tag{15}
$$
The sections are $2s$ by $2s$, of types FF, FP and PP. We prove, simultaneously for every free-box subsequential limit,
$$
 0\le\mu W(R,T)\le \exp[-\log(1/q)\,RT/(4s^2)] .                \tag{16}
$$
There is no hypothesis on the loop aspect ratio. Verifying (15) for every sufficiently large b remains open here.

For reference, the one-step transfer on a slice has kernel
$a(X)a(Y)\exp(b\sum_e\operatorname{ReTr}(X_eY_e^*))$,
with $a$ the square root of the slice Boltzmann weight. It is positive semidefinite by the power series of the real inner product, trace class by continuity and finite diagonal integral, with a simple strictly positive leading eigenfunction. Vertex gauge averaging gives the physical space and the positive leading vector is invariant. Periodic partition functions are physical traces by temporal gauge. Write
$Z_P(t;\Sigma)=\lambda(\Sigma)^t(1+R_t(\Sigma))$,
where $R_t$ sums the t-th powers of nonleading normalized physical eigenvalues.

We use two consequences of the cited C4 argument. At $t=2^j s$ on sections with both lengths in $[2s,2t]$,
$$
 R_t\le q^{t/s}/24 .                                            \tag{17}
$$
All free-box limits agree locally with the large periodic cubes by [C4, part 2](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/2-limits.md). To recall why, the ordinary ratio minus one is $p=(1+B_t)(1+R_t)/(1+B_{2t})-1$ for a nonnegative free-end spectral tail B. For $p<1$, both tails at t are at most p. Doubling a transverse length up to twice the current largest length costs at most $g(p)=[(1+p)(1+p^2)]^2-1$ by rotation, doubling time squares the bound for $p\le1/\sqrt3$. The inequality $g(g(x))^2\le24x^2$ on $[0,1/25]$ yields (17). The same argument with any fixed enlargement gives exponentially small tails at bounded aspect ratio. The one-face trimming estimate (9) of C4 part 2 uses half the distance to the farthest free face to shorten that distance at exponentially small cost. Iteration has at most six trims per distance, giving free-limit identification even for unbounded aspect ratios.

## Twist and two directions of growth

Take a periodic box of lengths $a,b',h$ in x,y,z and twist exactly one xy square per z, at fixed x and y, by the central minus sign. Write Z for the ordinary partition function and $Z^{\rm tw}$ for the modified one. Set
$$
 z(a,b',h)=\frac{Z-Z^{\rm tw}}{2Z}.
$$
Transfer along x presents $Z^{\rm tw}$ as an ordinary physical trace with insertion of the involution changing the sign of y-links across a y-cut in a slice. Indeed the cut preserves all slice plaquettes, commutes with the vertex action and changes just the indicated xy terms on the closing seam. This involution commutes with ordinary transfer and fixes its positive vacuum. Interchanging x,y gives the other direction. Thus $Zz$ is the odd-sector trace in either reading. In the z direction it is the **twisted partition function** $Z^{\rm tw}$ that is a positive transfer trace with a changed spatial potential, since one slice plaquette changes sign at every step and the inter-slice kernel is unchanged. In particular $0\le z<1/2$.

Let $u=2^j$, $n=2su$, $h=nu$, $z_u=z(n,n,h)$. At $u=1$ the odd trace fraction is at most $R_{2s}(2s,2s)\le R_s(2s,2s)^2\le q^2/576$.

First grow h to $4h$. Write $\lambda_-,\lambda$ for leading twisted and ordinary physical eigenvalues along the third direction and $r=R_{h/2}(n,n)$. By positivity,
$$
 Z^{\rm tw}(h)\le \lambda_-^{h/2} Z^{\rm tw}(h/2)
 \le\lambda_-^{h/2}\lambda^{h/2}(1+r),
 \qquad (\lambda_-/\lambda)^{h/2}\ge(1-2z_u)/(1+r).
$$
Using just the leading term in $Z^{\rm tw}(4h)$ and $R_{4h}\le r$ gives
$$
 z(n,n,4h)\le\tfrac12[1-(1-2z_u)^8/(1+r)^9]
 \le8z_u+\tfrac92r,\qquad r\le(q^u/24)^u .                      \tag{18}
$$
The bound for r uses (17) at $n/2$ and nonnegative power sums.

Now double both widths successively at height $H=4h$. The unnormalized odd trace at twice a period is at most its square by nonnegative power sums, in either direction. This yields
$$
 z_{2u}\le z(n,n,H)^4\frac{Z(n,n,H)^4}{Z(2n,2n,H)} .
$$
To control the cost, at height n apply ordinary transfer in the two widening directions. For either doubling, twice the log partition function minus the doubled log partition function is at most $2R_n$ on the corresponding transverse section. Thus
$$
 4\log Z(n,n,n)-\log Z(2n,2n,n)\le4R_n(n,n)+2R_n(2n,n).
$$
Replacing n by H in the last coordinate multiplies this upper bound by $4u$ and adds at most $4u R_n(2n,2n)$, since
$\log Z(a,b',H)-4u\log Z(a,b',n)$
lies between $-4uR_n(a,b')$ and 0. By (17) at $n/2$ for the first term and n for the other two, the log cost is at most
$$
 4u(4/576+3/24)q^{2u}=(19/36)u q^{2u}<u\log 2 .
$$
Consequently
$$
 z_{2u}\le2^u[8z_u+(9/2)(q^u/24)^u]^4,\qquad
 z_u\le q^{u^2}/(64\cdot 2^u)\quad(u\ge2).                       \tag{19}
$$
Indeed $2(8/576+9/48)^4<1/256$ starts the induction. For $u\ge2$ the normalized right side after extracting $q^{4u^2}$ is at most $2^{-3u}(1/8+(9/2)/12^u)^4\le 2^{-2u}/64$. This construction uses the equality $4h=(2n)(2u)$.

## Charged trace and infinite volume

For $R\le n/2$, $1\le T<n$, use y as time, with physical scalar transfer A. On matrix-valued slice functions with normalized Hilbert-Schmidt norm take the same raw transfer componentwise restricted to the equivariant space
$F(g X)=g_o F(X)g_r^*$,
where o and r are endpoints separated by R along x. Call this positive operator B. Multiplication by the straight transporter from o to r is an isometry I from scalar physical to equivariant space. Temporal gauge and cancellation of the two endpoint actions give
$$
 Z\,\mathbb E W=\operatorname{Tr}(A^{n-T} I^*B^T I),\qquad
 \operatorname{Tr} B^n=4Z\,\mathbb E(p_o p_r).
$$
For the first identity, insert the two spatial lines at slices 0 and T, contract their matrix indices by the normalized trace and place the gauge projection at the closing seam outside the loop. Between the insertions the equivariant subspace is preserved. For the second, average the raw trace over the seam gauges with their endpoint actions on matrices. The character on the matrix fiber is the product of the two unnormalized endpoint traces, real for SU(2). Each seam product is the Polyakov line in temporal gauge. Here $p_i$ denotes its half trace.

By positivity and trace Hölder (I has norm one),
$$
 0\le\mathbb E W\le(\operatorname{Tr}B^n/Z)^{T/n}.
$$
Transfer along x and use multiplication by the half trace of a winding y-line. This operator has norm at most 1 and interchanges the two parities. Split the trace into the two possible parities on the segment of length R. Hölder on the two segments bounds $\mathbb E(p_o p_r)$ by
$z_u^{R/n}(1-z_u)^{1-R/n}+(1-z_u)^{R/n}z_u^{1-R/n}\le2z_u^{R/n}$.
Thus $\mathbb E W\le 8^{T/n} z_u^{RT/n^2}$ for these periodic boxes.

Take any fixed rectangle in the xy plane. Along z it is a multiplication operator of norm at most 1. Its expectation on either the $n,n,h$ torus or the $n,n,n$ cube differs from that of the same transverse vacuum by at most $2R_n(n,n)$ since $h\ge n$. This tends to zero by (17). Apply C4's free-limit comparison to the cubes and use (19) with $u^2/n^2=1/(4s^2)$. This proves (16) for every fixed pair of integers with the same constants. Permuting the axes handles all planes.
