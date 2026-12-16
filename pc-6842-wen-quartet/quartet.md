# Localization in Pauli distance and the four-dimensional trial space

Use the sign selected by (6) and the corresponding basis of [the centered form](center.md). Let $\Psi$ be the transformed exact ground vector, $g$ the transformed coordinate cutoff and $f=g\Psi$. Then $\|f\|^2\ge1/3$ and
$$
 \langle f,(\widetilde H-E) f\rangle=O(L^{-\infty}),\qquad
 \mathcal M[f]\le CL
$$
by (5), (6) and (15).

## 1. Bandwidth in the correction distance

For each consistent syndrome $s$ choose a minimum-weight Pauli $E_s$ carrying the code to that syndrome. Such a Pauli exists, for instance by joining check pairs by paths on the two graphs. Put $w(s)=\mathrm{wt}(E_s)$ and let $w$ be this diagonal observable. Thus $w=0$ on $P$, and only there. Multiplication by a Pauli of weight $a$ changes $w$ by at most $a$ by using it in both directions. Therefore an arbitrary operator $V$ supported on $a$ sites has bandwidth at most $a$ in $w$, by expansion in Paulis. A bound on its norm need not pay for that expansion.

For a fixed real Lipschitz function $0\le\chi\le1$, put $C_\chi=\chi(w/L)$. If $V$ has that bandwidth,
$$
 \|[C_\chi,[C_\chi,V]]\|\le
 (2a+1)\operatorname{Lip}(\chi)^2(a/L)^2\|V\| .                       \tag{16}
$$
Indeed on each shift diagonal of the integer grading the blocks have orthogonal input spaces and orthogonal output spaces. The two commutations multiply the blocks by the squared scalar difference. Every $Q_{ir}$ commutes with $C_\chi$. Thus the two-sided property of $D_{ir}$ and the vanishing no-defect compression of $T_{ir}$ survive (16).

Suppose $\chi$ is constant below some fixed $\alpha>0$, including the option of being one there. Let $C_\eta=\eta(w/L)$ be a Lipschitz cutoff equal to one for arguments $\ge\alpha'$ where $0<\alpha'<\alpha$, and zero near zero. Then
$$
 \left|\langle f,[C_\chi,[C_\chi,\widetilde H]] f\rangle\right|
 \le C_{\chi,\eta} L^{-2}\mathcal M[C_\eta f]
             +O(L^{-\infty})\mathcal M[f].                           \tag{17}
$$
One may also use $C_\eta=I$. To verify it, all the diagonal defect and oscillator terms in (12) commute with $C_\chi$. For $r\le L^{1/4}$ the spin supports have size $a\le C(r+1)^2=o(L)$, so both endpoints of each nonzero block in the double commutator must have weight at least $\alpha' L$. Insert $C_\eta$ on both sides. The factor $(2a+1)a^2$ in (16) is polynomial in radius, absorbed by rapid decay when repeating (11) and (13). Larger radii and remainders are superpolynomially small relative to $\mathcal M$ as in Section 2 of [center.md](center.md). For these terms use the norm bound $4\|V\|$ for the spin double commutator and (7) for any coordinate multiplier. This proves (17) without imposing a cutoff on the bosonic Hilbert space.

## 2. Iteration

The exact cutoff identity is
$$
 \begin{split}
 \langle C_\chi f,(\widetilde H-E) C_\chi f\rangle
  &=\langle\Psi,C_\chi^2(\nabla g)^T h(\nabla g)\Psi\rangle\\
  &\quad-\tfrac12\langle f,[C_\chi,[C_\chi,\widetilde H]] f\rangle .
 \end{split}                                                        \tag{18}
$$
Use the eigenvalue equation with $g^2 C_\chi^2\Psi$. The derivative operator commutes with the spin cutoff and the spin-dependent potentials commute with $g$. Equivalently expand the double commutator with the product cutoff. All cutoffs preserve the form domain. The first term is $O(L^{-\infty})$ by (6).

Take $\chi$ zero below $\alpha$ and one above a larger fixed threshold. It removes the code. The second estimate of (15) and (17)–(18) give
$$
 \mathcal M[C_\chi f]\le C_{\chi,\eta}L^{-2}\mathcal M[C_\eta f]
                 +O(L^{-\infty}).
$$
For any prescribed power use that many nested ramps with successively smaller positive thresholds below $\alpha$, ending with the identity. The starting bound is $CL$. Hence for each fixed $q>0$,
$$
                \mathcal M[\mathbf1_{w\ge q L} f]=O(L^{-\infty}).  \tag{19}
$$
Here the sharp projection commutes with the form defining $\mathcal M$, so it is bounded by a ramp already equal to one there. The constants can depend on the ramps. The threshold for the site couplings was fixed before the iteration.

Now let $\chi$ be one up to $1/10$ and zero from $1/5$ onwards. By (19) the vector $v=C_\chi f$ has squared norm at least $1/4$ for large $L$. Applying (17)–(18) with an earlier ramp supported away from zero gives
$$
       \langle v,(\widetilde H-E)v\rangle=O(L^{-\infty}),\qquad
       \mathcal M[v]\le CL .                                        \tag{20}
$$

## 3. Replication, including the discarded terms

Use coordinates $|s,\ell\rangle=E_s|0,\ell\rangle$ from a fixed orthonormal code basis indexed by $\ell=1,\ldots,4$. Compress to $w\le L/5$. For a Pauli $D$ of weight $a< L/2$ its matrix block between $s$ and $s'$ is the compression of $E_{s'}^\dagger D E_s$ to the code. This has weight at most $2L/5+a<L$. By [the code properties](spin.md) it is a scalar times identity on the labels, also when the scalar is zero. Thus every such local operator compresses to an operator on the syndrome coordinate tensored with $I_4$. This statement is about matrix elements, not an invariance claim for the low-distance subspace.

In (12) retain the scalar, oscillator and diagonal terms and the local terms of radius $r\le L^{1/4}$. Call the resulting form $H_{\rm short}$. Its compression has exactly this tensor property, now with the oscillator included alongside the syndrome. The omitted part has absolute form at most $O(L^{-\infty})\mathcal M$ on **all** vectors. Also $\mathcal M$ has the same tensor property.

Write $v=\sum_{\ell}v_\ell\otimes|\ell\rangle$. By (20) at least one nonzero $v_\ell$ has Rayleigh quotient for the compressed short form at most $E+O(L^{-\infty})$ by weighted averaging. To control its normalization, apply the first inequality of (15) to the **normalized** component placed at any one label. Its support is still in the chosen field well. The full energy differs from the short energy by at most $O(L^{-\infty})\mathcal M$ on that vector, which is absorbed on the left of (15). Thus the normalized component has $\mathcal M\le CL$, regardless of its original size. This step prevents loss on a tiny component.

There is a second way to make this selection. Let $v^{(\ell)}=v_\ell\otimes|\ell\rangle$. The short energy and $\mathcal M$ are exactly additive over these four components. The sum of their four **full** excess energies is therefore bounded by
$$
 \sum_\ell\langle v^{(\ell)},(\widetilde H-E)v^{(\ell)}\rangle
 \le \langle v,(\widetilde H-E)v\rangle
      + O(L^{-\infty})\big(\mathcal M[v]+\sum_\ell\mathcal M[v^{(\ell)}]\big)
 =O(L^{-\infty}).
$$
Every term on the left is nonnegative. Choose the heaviest component, with squared norm at least $1/16$. Its normalized full and short excess energies are both $O(L^{-\infty})$, with $\mathcal M\le CL$. This alternative needs no inference from a small total error after division by an arbitrarily small norm.

Tensor the normalized vector selected by either argument with the entire four-dimensional label space. Every unit vector in the resulting subspace has identical short-form expectation and identical $\mathcal M$. The discarded terms therefore cost $O(L^{-\infty})$ uniformly on the trial space. The min-max principle proves (2). This concludes the argument without a uniform bath gap, an analyticity radius in total coupling norm, or a claim about the identity of level five.
