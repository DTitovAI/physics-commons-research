# 4. A comparison with a specified quotient Wilson family

Let $G=\widetilde G/K$. The flat sum of Part 1 need not be a Wilson family with faithful action on $G$. In particular neither an arbitrary identification of bare couplings nor a common Lie algebra gives the endpoint comparison. Here is a sufficient, local-insertion estimate with a quantitative loss budget. It allows different local field prescriptions at the two endpoints and requires no Ward inequality on the interpolation.

## Physical inputs

Work on matched grids with two **given** Wilson weights $W_C$ and $W_Q$ in faithful representations of the cover and quotient respectively, with specified running parameters and physical time units. Pull $W_Q$ back to the cover. Require the following for this use of the result.

1. The periodic cover limit has an invariant unit vacuum, unique zero-energy line and gap at least $m>0$. The separated tests below, including the spatial replicas needed in Theorem 2, have its clustering limits. All tests at the cover endpoint are chosen to descend link by link to the quotient.
2. The quotient endpoint has the specified physical reconstruction with invariant unit vector, nonnegative self-adjoint generator $H_Q$ and nonzero vacuum complement. Its kernel on this complement and its gap are to be tested. The centered word vectors used below have dense linear span in this complement.
3. Use the D15 order, mesh to zero before increasing period, with separated smearing and a common phase choice within each theory. Require the regulator limits employed below for the indicated words at each fixed positive time. If periodic data are mixed, the selected endpoint pairings and the necessary bounds have to be justified separately, for example by the support argument in Part 2 where applicable. Conditioning on a phase before applying reflection positivity is not assumed valid.

These require substantial physical input. No equivalence of all local correlations between the two endpoints is assumed.

## Exact path

At a fixed cutoff and period put $W_s=W_C^{1-s} W_Q^s$, $0\le s\le1$. Average uniformly over flat markings $b$ before normalization as in Part 1 with weight $\prod_p W_s(b_pU_p)$. Call joint expectation $E_s$. At zero this gives the flat sum on the cover. At one the marking disappears, and Haar measure projects to Haar on $G$, so the result is exactly the prescribed quotient theory. This path is only a comparison of finite integrals.

For each word and physical displacement $t$ choose a differentiable, uniformly bounded at this fixed regulator, positive-time family $B_s$ of quotient-link tests with bounded derivative, supported in the interior of the time half. For example interpolate linearly between two specified discretizations on a common compact support. Include the shift by $t/2$ away from a fixed time site plane, with a consistent mesh approximation. Its reflection $\Theta$ includes conjugation. Put
$$
 X_s=B_s-E_sB_s,\quad C_s=E_s[(\Theta X_s)X_s],\quad
 L_p=\log W_Q(U_pK)-\log W_C(b_pU_p).
$$
Here $W_Q(U_pK)$ denotes evaluation on the quotient. The time-direction instance of (3) gives $C_s\ge0$. Differentiation of the finite integral gives the real derivative
$$
 J_s=\partial_s C_s
 =2\operatorname{Re} E_s[(\Theta X_s)\dot B_s]
   +\sum_p\operatorname{Re}\operatorname{Cov}_s((\Theta X_s)X_s,L_p).     \tag{14}
$$
Covariance here uses the product as written. Reflection invariance after summing all flat marks gives the adjoint relation. The derivative of the centering constant drops out since both centered means vanish. The derivative of the measure is the sum of centered scores $L_p-E_sL_p$. This formula includes the cost of changes of normalization and field mixing. It does not treat the insertions as independent.

## Theorem 6. A one-sided rate budget

Let $\lambda>0$ and $0\le\gamma<\min(\lambda,m)$ be common to the total family. Choose a fixed $a_B>0$ per word in the units of its pairing. The sufficient estimate is
$$
 \limsup_{t\to\infty}\frac1t\,
 \limsup_{\text{period}\to\infty}\limsup_{\text{mesh}\downarrow0}
 \int_0^1 \frac{[J_s(t)]_+}{C_s(t)+a_B e^{-\lambda t}}\,ds
 \le\gamma .                                                        \tag{15}
$$
An unbounded time sequence per word suffices. The sum and real part in (14) are taken before the positive part, so cancellations between sites and counterterms are retained. A bound on the exact signed derivative integrated without the positive part would just compare the endpoint logarithms.

Under the stated hypotheses and (15),
$$
 \ker H_Q=\mathbb C\Omega_Q,\qquad
 \min(\lambda,m)-\gamma\ \le\
 \inf\sigma(H_Q|_{\Omega_Q^\perp})<\infty .                          \tag{16}
$$

**Proof.** The integral in (15) bounds $\log[(C_1+a_B e^{-\lambda t})/(C_0+a_B e^{-\lambda t})]$ from above. At fixed $t$ the flat starting value converges to the untwisted cover value by Theorem 2 applied to the word, its reflection and their product, before subtracting the means. The product fits inside the three spatial half-slabs. Thus that limiting value is at most $\|v_{C,B}\|^2 e^{-mt}$, where $v_{C,B}$ is the centered cover vector before the time shift. The endpoint at one converges to the quotient pairing $\langle v_{Q,B},e^{-tH_Q}v_{Q,B}\rangle$. For any $\epsilon>0$ and all sufficiently large times of the sequence this is bounded by
$$
 (\|v_{C,B}\|^2+a_B)\exp[-(\min(m,\lambda)-\gamma-\epsilon)t].
$$
Any positive spectral weight of $v_{Q,B}$ in $[0,b]$ with $b<\min(m,\lambda)-\gamma$ contradicts this after choosing $\epsilon$ small. The spectral projection is bounded, so vanishing on all these vectors implies vanishing on their closed span. This also rules out a second vacuum. Finiteness of the lower edge follows from nonzero complement and exhaustion by bounded energy intervals.

For a flat-only reconstruction on the same total words, Theorem 2 alone gives equality of every matched matrix element by polarization, and the gap passes without loss. For (16) there is no need for the cover list to be total. Totality on the **receiving** space is critical. An invisible tensor factor with a nonnegative gapless generator can leave all tested correlations unchanged. One explicit model appends $H'=0\oplus M_x$ on $\mathbb C\oplus L^2(0,1)$ with $M_x$ multiplication by $x$, adds this generator on the tensor product and tests only the original operators tensored with identity. The new vacuum is still unique, but the full gap is zero. This example tests the logical hypotheses only.

## Remaining issue

Neither the cover gap, the D15 physical identifications, nor (15) has been proved for a four-dimensional continuum Wilson trajectory here. Even a perfect comparison cannot prove the missing base gap for simply connected groups. A bound on only a fixed interval of times in (15), an uncontrolled growth of the number of plaquettes or an omitted derivative of the fields does not supply (16). The constants in this test can depend on the group.
