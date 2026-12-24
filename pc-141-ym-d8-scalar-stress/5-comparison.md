# 5. Independent conventional reading and conversion to X

## Convention and precise scope

Compare with massless pure Yang–Mills in Euclidean Landau gauge, dimensional regularization in $4-2\epsilon$, modified minimal subtraction at common scale $\bar\mu$ with $\bar\mu r=1$. Use canonical kinetic term $S/4$, curvature $dA+g[A,A]$ in components and the color norm of [section 1](1-inputs.md). The propagator is the transverse projector divided by $k^2$. The separated physical quotient drops BRST-exact insertions and equation-of-motion contacts. Use the renormalized even gauge-invariant scalar $S$ and the physical translation stress with
$$
 T^{\rm cl}_{ij}=-F^a_{ik}F^a_{jk}+\delta_{ij}S/4,\qquad
 \theta=\frac{\beta(g)}{2g} S,\qquad \beta(g)=-b g^3+O(g^5).
$$
Use the trace equation modulo the unit and redundant terms. See [Meyer, equations 2.1–2.4](https://arxiv.org/pdf/0806.3914#page=3). In using standard color conventions, first translate $b g^2$ as a whole. For instance $g_{\rm t}^2=N g_{\rm std}^2$ in a 't Hooft convention for $SU(N)$, so the beta coefficient multiplying $g_{\rm t}^2$ divides by $N$. Rescaling an orthonormal color basis by a constant scales the commutator components by that constant and the coupling inversely. Thus the one-loop invariant stays fixed.

This comparison uses the conventional translation Ward normalization, trace anomaly, separated physical operator quotient and ordinary perturbative exterior expansion with power-log bounds through the orders used. These are **conventional-side inputs**. In particular, for the tensor reading it suffices to assume ordinary separated factorization for the two products used in sections 2 and 3 with a power improvement beyond the retained output, at orders zero through two. One can instead take the vanishing outer flux and the scalar projection formula (1) through degree two as the conventional asymptotic conditions. No assumption equating the submitted integrals to conventional integrals is used. No uniform analytic remainder for an actual sum of conventional perturbation theory is assumed or inferred.

## Scalar check and trace of the product

For pure $SU(N)$ use [Becchetti and Bochicchio, equations 3.4–3.7](https://arxiv.org/pdf/1810.08527#page=10) and [4.9–4.10](https://arxiv.org/pdf/1810.08527#page=14), with the separated scalar coefficients based on [Zoller and Chetyrkin](https://arxiv.org/abs/1209.1516). Their displayed leading coefficients, translated to the present coupling, give
$$
 \frac{G_{\rm conv}(w)}{G_{\rm conv}(e)}
 = |w|^{-8}\big[1+4b g^2\log |w|\big]+O(g^4),
 \qquad
 C^{S}_{SS,{\rm conv}}(w)
 = \frac{4b g^2}{\pi^2 |w|^4}+O(g^4).
$$
In the first formula the term $2b g^2\log(\bar\mu^2 |x|^2)$ is differenced at $x=rw$ and $x=re$. The bare scale logarithm and all one-loop constants in that representation cancel. In the second, use only the noncontact term. The separated tree scalar output is zero as also seen by the free triangle. Replacing the bare coupling by the renormalized one does not change this first nonzero term. Multiplying the second formula by $-b g^2/2$ gives
$$
 C^{S}_{\theta S,{\rm conv}}(w)
 =-\frac{2 b^2g^4}{\pi^2|w|^4}+O(g^6),
$$
independently of the scale-flow extraction of [section 4](4-trace.md). The trace starts at total power four from the order-two anomaly times the order-two scalar coefficient. This is a selected term of that order, not a general two-loop evaluation.

For other compact simple algebras these pure-gauge one-loop coefficients have the same color reduction. At order $g^2$ the two structure constants come from two cubic factors or a single quartic, counting the nonlinear pieces of $S$ too. All remaining color contractions use the metric. A self-contraction at an antisymmetric pair vanishes. For a scalar vacuum pair the connected color factor is $f^{abc}f^{abc}=d C_{\mathfrak g}$. For the projection onto the two-leg singlet it is $f^{acd}f^{bcd}=C_{\mathfrak g}\delta^{ab}$, after normalization. Equivalently project with a third scalar and divide by its tree pair. Disconnected vacuum pieces and the tree three-scalar term vanish. The same factors enter the one-loop counterterms. This extends the comparison within the stated pure-gauge physical quotient. There is no use of a higher Casimir universality assumption.

## Conventional tensor coefficient

Independently form $W^{\rm conv}=\langle T S_0 S_0\rangle_{\rm conv}/G_{\rm conv}$. Its separated trace vanishes through order two by the anomaly and the zero Maxwell triangle. The physical stress has zero anomalous dimension, and the two identical scalar anomalous factors cancel in this ratio. Thus the scale equation gives joint homogeneity of degree $-4$ through order two. Indeed, simultaneous shape scaling acts after stripping the engineering power by a coupling derivative times a beta function beginning at degree three, which annihilates the constant term. In the pure perturbative vacuum the stress one-point is zero. The conventional exterior hypothesis above kills the outer flux by the same identity-channel estimate as in section 2. Translation flux at each scalar is its positional derivative. Therefore the two centered fluxes each equal
$$
 -\tfrac12 \ell\,\partial_\ell\log G_{\rm conv}(\ell)
 = 4-2b g^2+O(g^4)
$$
through one loop. Here logarithmic derivatives mean ratios of formal series. The same rotational average over the second scalar isolates the even scalar output, yielding the tensor in section 3 with $g$ in place of $u$. The free component $C_{nn}$ is also checked directly by the single Wick contraction in [flux.py](flux.py). This route uses the **conventional** scalar two-point function, independent of the native short-distance trace data.

## Why finite changes cancel here

For the X reading use the [position prescription](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/MSConversion.lean). Call the signed slope-normalized real connected triangle in the raw position frame $v(g)=g+v_2g^2+v_3g^3+\cdots$. It uses the profile after connected subtraction, with the constant subtracted and division by the signed $c_T$. Then
$$
 g=f(u)=u+f_2u^2+f_3u^3+\cdots,\qquad f_2=-v_2,\quad f_3=2v_2^2-v_3 .
$$
Apply the reparametrized equal-weight frame $Z$ to inputs and its inverse to outputs. On the weight-four scalar line, signed-axis symmetry forces $Z S=\zeta S$ and $\pi_S Z^{-1}=\zeta^{-1}\pi_S$. Thus the scalar ratio cancels $\zeta^2$, and the product projection cancels $\zeta$ against $\zeta^{-1}$. The stress must itself be the Ward series in the chosen basis. Transport an existing physical tensor into X by the inverse field map before inserting it. This cancels its forward leg, even if individual tensor coordinates mix. This is a comparison of **Ward-normalized observables** on the two sides, without an identification of every stress coordinate. Finite lift changes that reduce to such transformations drop out. The proof does not classify general evanescent mixing, improvements outside the physical quotient or overlapping counterterms.

Since $f'(0)=1$, the displayed first nonconstant orders are unchanged in X. We allow $O(u^3)$ after degree two and $O(u^5)$ after degree four, including possible odd powers. At fixed $\bar\mu r=1$ the one-loop tensor also implies, by its length running, the same degree-four radial shape logarithm as in section 4. The conventional remainder symbols denote uncomputed formal orders, while the matched remainders are asymptotic bounds on compact separated sets.

## A boundary of the argument

For the earlier [YM-D15 stress measurement](https://github.com/OpenRSI-Foundation/physics-commons/issues/6837), if its conventional expansion is $a g^4+c g^6+O(g^8)$, then its $u^5$ and $u^6$ coefficients are respectively $4a f_2$ and $c+a(4 f_3+6 f_2^2)$. Even an exact one-loop scalar answer does not evaluate the latter without the finite triangle data. The selected prescription fixes those data in principle. We have not evaluated them. The present product comparison circumvents that dependency at its stated orders only.
