# 4. The trace at the next nonzero order and a scale identity

We first give a finite argument requiring no differentiation of the physical running coupling. The formal all-order statement at the end explains what is and is not fixed beyond this check.

## Finite difference

Use $A_r$ at $x=0$ averaged over $y=\ell v$ as in [section 3](3-product.md). Changing $r$ to $e^h r$ exactly changes $(\rho,\ell)$ to $(e^h\rho,e^h\ell)$ at fixed $r$, including the area and displacement factors. Apply the increment lemma to this averaged flux minus 4 with $p=2,c=-2b$. It follows at fixed $h$ that
$$
 A(e^h\rho,e^h\ell)-A(\rho,\ell)=-4 b^2 h u^4+O(u^5).
$$
This is a statement about coefficients through order four. Now take $\rho\to0$ **in each coefficient**, with $t=-\log\rho$. The extraction error vanishes and the leading polynomial is independent of spectator radius. Hence the polynomial difference $p(t-h;u)-p(t;u)$ is zero in degree three and $-4b^2h$ in degree four. A polynomial with zero first difference is constant. We obtain
$$
 p(t;u)=4-2b u^2+c_3u^3+(c_4+4b^2t)u^4+O(u^5).
$$

The annulus between radii $\rho$ and $e^h\rho$ at **fixed** $\ell$ gives a second reading. For $h>0$ and $e^h\rho<\ell$, divergence gives
$$
 A(e^h\rho,\ell)-A(\rho,\ell)
 =\int_0^h \int_{S^3}(\rho e^s)^4
       \sum_i\overline W_{ii}(\rho e^s n;0,\ell)\,d\Sigma_n\,ds .
$$
The leading coefficients of the right side are $\int_0^h q(t-s;u)\,ds$ by (1), with errors going to zero at each order. On the left the leading difference is again $p(t-h;u)-p(t;u)$ since neither polynomial depends on $\ell$. The polynomial identity therefore holds for each $h$, for all $t$. Differentiating the polynomials in $h$ at zero yields $q=-\partial_t p$. Thus, for $n=w/|w|$,
$$
 \boxed{\sum_i C_{ii}(w;u)=-\frac{4 b^2 u^4}{\Omega |w|^4}+O_K(u^5)}
$$
and
$$
 \Omega |w|^4 C_{nn}(w;u)=
 4-2b u^2+c_3u^3+(c_4-4b^2\log|w|)u^4+O_K(u^5).
$$
In particular the leading trace coefficient is absolute even though the next finite radial constants $c_3,c_4$ are undetermined here. The trace insertion is $\theta$, with the vacuum part removed in the cluster, and the output remains $S$. The result uses $t_2^2$, not the sign of the native trace multiplier. If one divides by that multiplier to ask for $SS\to S$, the sign matters.

For this finite proof, division by the physical trace two-point function loses four orders. Expansions of the physical two- and three-point functions through order eight with $O_K(u^9)$ errors suffice for $W$ through order four. Stress-vector asymptotics one term further give that accuracy. In the exterior step only finitely many coefficients are needed. The error at fixed separated $w$ for the projected measured coefficient follows directly from the corresponding OPE bound.

## A reusable formal identity

For the all-order version assume the same inputs at every fixed order. Let $F_h(u)$ be the formal expansion of $e^{8h}D_r(0,e^h e)$, $|e|=1$. Define
$$
 B_h(u)=u\left(\frac{F_h(u)}{a u^4}\right)^{1/4},\qquad
 U_h=B_0^{-1}\circ B_h ,
$$
where the root of the unit series starts at one and the inverse is compositional. The coefficients are smooth in $h$ by shape regularity. This operation is legitimate also on asymptotic expansions. Take the near-one branch after removing the leading term. Since the shifted coupling is positive and its ratio to the original tends to one, the two fourth roots of the same physical quantity agree on that branch after restoring their leading factor. Reversing the resulting near-identity series through any finite degree gives the expansion of $u(e^h r)$ in powers of $u(r)$, without differentiating $u$. Uniqueness gives $U_{h+k}=U_h\circ U_k$. Section 2 yields
$$
 U_h(u)=u+b h u^3+O(u^4),\qquad
 B_{\rm len}(u)=\left.\partial_h U_h(u)\right|_{h=0}=b u^3+O(u^4).
$$
This is the generator for **length**, with opposite sign to the usual energy convention. The same exact scale change for the flux now reads $A(e^h\rho,e^h\ell;u)=A(\rho,\ell;U_h(u))$ as formal series. Extract its polynomial at each order as above. The fixed-spectator annulus applies to every coefficient as well, giving
$$
 p(t-h;u)=p(t;U_h(u)),\qquad
 q(t;u)=-\partial_t p(t;u)=B_{\rm len}(u)\,\partial_u p(t;u).
$$
Thus the trace at unit separation is determined from lower radial orders and length running. Unknown integration constants of the radial function are not supplied by the identity. It imposes a test on comparisons, and does not prove all-order matching of the two prescriptions.
