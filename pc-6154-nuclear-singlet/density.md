# Exact preservation of the physical density

Use Sections 2–3 of [proof.md](proof.md) and the localization estimates in [localization.md](localization.md). All constants may depend on the fixed triangle and fixed lower coupling. Let $\kappa=\sqrt{-2e}$ and $\epsilon=1/10$. Choose $L=K\log(1/t)$, with $\kappa K>40$. On the one-assignment box $|x|,|y|\le2L$ write
$$
b=\sqrt2\,\Psi_1/\Phi,\quad z=t^3 z_3+t^4 z_4,\quad r=z/\Phi.
$$
The evaluation of a full spatial wavefunction in this box is at $(x,Re_3+y)$. All gradients below are the six-dimensional gradients.

**Estimates used.** On this box the following bounds hold for sufficiently small $t$,
$$
\|b-1\|_\infty=O(t^{2-\epsilon}),\qquad
\|r\|_\infty=O(t^{3-\epsilon}),\qquad
\|\Phi\nabla b\|_2=O(t^{2-\epsilon}),\quad
\|\Phi\nabla r\|_2=O(t^{3-\epsilon}). \tag{D1}
$$
Indeed $\Phi\ge c\exp[-(\kappa+\delta)(|x|+|y|)]$ and each coefficient of the orbital expansion is at most $C_j\exp[-(\kappa-\delta)(|x|+|y|)]$. Choose $\delta>0$ so small that $8K\delta<\epsilon/2$. Use an integer $m>4K(\kappa+\delta)+12$ in the dual potential and expansion. Division of the absolute remainder by $\Phi$ on the box therefore costs less than the displayed tolerances. The gradient estimates use $\Phi\nabla b=\nabla(\sqrt2\Psi_1-\Phi)-(b-1)\nabla\Phi$ and the corresponding identity for $r$. They need no lower bound for a derivative at a nucleus.

## 1. Center with compact support

Choose a smooth radial cutoff $\chi_L$ equal to one up to $L$, zero from $2L$ on and with gradient $O(1/L)$. Use it separately in each variable and define
$$
P_x f=\chi_L(x)\left(f-\frac{E_x(\chi_L f)}{E_x\chi_L}\right),\qquad
P_y f=\chi_L(y)\left(f-\frac{E_y(\chi_L f)}{E_y\chi_L}\right).
$$
Let $r_c=P_xP_y r$, with $r$ defined globally for this operation. The two maps commute. The result vanishes off the box and satisfies $E_x r_c=E_y r_c=0$ **exactly**. We have
$$
\|\Phi(r_c-r)\|_{H^1}=O(t^8),\quad
\|r_c\|_\infty=O(t^{3-\epsilon}),\quad
\|\Phi\nabla r_c\|_2=O(t^{3-\epsilon}). \tag{D2}
$$
For the first bound conjugate $P_x$ by multiplication by $\Phi$. On $z$ this gives $\chi_L z-\chi_L u\langle\chi_L u,z\rangle_x/E_x\chi_L$, with a partial scalar product. It is uniformly bounded on $H^1$ since $\chi_L u$ is uniformly bounded in $H^1$ and the denominator tends to one. In the scalar product replace $\chi_L$ by $\chi_L-1$ using separate orthogonality. Both the lost tail and its partial scalar product, including the derivatives in the other coordinate, are exponentially small in $L$ by weighted $H^1$ decay of $z_j$. The same reasoning holds in $y$. For the supremum bound use the two weighted averages on the box and (D1), and then use the product rule for the gradient as in (D1).

## 2. Alter the joint law, retaining its two marginals

Write $\alpha=\lambda-1$. On this box set
$$
\widetilde\Psi_\lambda=\frac{\Phi}{\sqrt2}\sqrt{b^2+2\alpha r_c}.
$$
Copy by transposition to the other box, disjoint for large $R$. Everywhere else keep $\Psi_1$. This is nonnegative and defines an $H^1$ function because $b$ stays between $1/2$ and $3/2$, the perturbation is uniformly small, and the correction vanishes at the box boundaries. The added probability in the first box is $\alpha\Phi^2 r_c$, whose two marginal integrals vanish identically. The same is true for its transpose. Thus we get a symmetric, normalized amplitude with both original marginals, with no adjustment at infinity.

For the size of the correction define
$$
H(b,q)=\sqrt{b^2+2\alpha q}-b-\alpha q .
$$
In this range its magnitude is bounded by $C |q|(|b-1|+|q|)$, its first partial derivative by $C|q|$ and its second-variable derivative by $C(|b-1|+|q|)$. Apply (D1)–(D2) to the product rule for $\Phi H(b,r_c)$. This crude bound alone gives order $t^{5-2\epsilon}$ in $H^1$, already sufficient for a strict sign with an $o(t^9)$ remainder.

For the stated $O(t^5)$ bound use the following refinement. Write $s=|x|+|y|$. On the same box keep the exponential instead of replacing it by its supremum. The suprema of $e^{-2\delta s}|b-1|$ and $e^{-2\delta s}|r|$ are $O(t^2)$ and $O(t^3)$. The same holds for $r_c$ with $O(t^3)$ by the uniform exponential moments in each centering average. Moreover $\|e^{2\delta s}\Phi\nabla b\|_2=O(t^2)$ there. Indeed use the coefficient expansion with the weighted $H^1$ bounds and multiply its absolute $H^1$ error by at most $e^{8\delta L}$. For the term $(b-1)\nabla\Phi$ use the $4\delta$ exponential moment. Likewise $\|e^{2\delta s}\Phi\nabla r_c\|_2=O(t^3)$ by (D2) for the tiny $H^1$ difference on the box and the weighted bound for $z$. Therefore the term with $\nabla\Phi$ in the product rule costs $O(t^5)$ by the $4\delta$ moment and both chain-rule terms cost $O(t^5)$ by the $2\delta$ bounds. This proves
$$
\widetilde\Psi_\lambda-\Psi_1
=\alpha\Phi r_c/\sqrt2+O_{H^1}(t^5)
$$
on this assignment and likewise on its transpose, with errors extended by zero. Replace $\Phi r_c$ by $z$ cut off in the large assignment box of [localization.md](localization.md), using (D2) and exponential tails. By (5) of the main proof we obtain (6) globally. Crucially the exponentially small truncation errors above are errors of **comparison**. The trial density itself is exact.
