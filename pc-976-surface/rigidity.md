# When a zero reading constrains the filling

[Definition](proof.md) · [Comparison with the reversed side of a flat graph](geometry.md)

This is an additional one-sided rigidity theorem. Its index test requires no choice of exterior reference and applies to some surfaces on which both expansions change sign. The obstruction at the endpoint also applies to prescriptions unrelated to spinors.

## 1. A boost-invariant threshold

On a connected sphere with a compact oriented DEC filling write the dimensionless operator in either normal frame as
$$
 T=\begin{pmatrix}-x&A^\dagger\\ A&-y\end{pmatrix},
 \qquad x=R(H+\mathrm{tr}_S K)/2,\quad y=R(H-\mathrm{tr}_S K)/2 .
$$
Here $A$ is the off-diagonal chiral Dirac block including the normal connection, distinct from the full covariant derivative $\mathcal A$. Use $w_-=\max(-w,0)$ and define
$$
 \beta=\|\sqrt{x_-}\, A^{-1}\sqrt{y_-}\|_{L^2_-\to L^2_+}.           \tag{10}
$$

**Theorem.** If $\beta<1$, every zero of the assigned **mass** requires a nonzero Sen-parallel spinor on the filling. In particular strict dominance $\mu>|j|$ anywhere implies positive mass. Zero **energy** requires two independent Sen-parallel spinors, hence the filling has flat spacetime initial data, locally realizable in Minkowski space. The latter condition concerns the Gauss and Codazzi equations for the filling, not vanishing intrinsic spatial curvature. No global embedding conclusion or inference about the future spacetime is made. A single spinor is a weaker conclusion, allowing null behavior. On a time-symmetric filling one spinor already forces local Euclidean flatness by the $SU(2)$ holonomy representation.

The same conclusions hold whenever the strict relative count $i(0)=0$. The sufficient condition (10) is sharp as a uniform strict threshold. In particular $\beta=0$ if either $x$ or $y$ is everywhere nonnegative. No uniform positive lower bound for either trace is needed.

**Invertibility and gauge.** In dimension two the intrinsic chiral Dirac block $D^+$ on a sphere is invertible. By uniformization and the conformal spinor transformation $D_{e^{2u}g}(e^{-u/2}\psi)=e^{-3u/2}D_g\psi$ in the frame identification, the kernel and the opposite kernel reduce to the round ones, zero by positive curvature. On a sphere write $Z=d\phi+*d\psi$. On the plus line $c_a=-\Gamma\sigma_a$ acts as $\sigma_a$, and $c(*\xi)$ there is $i c(\xi)$ up to the orientation sign. Thus in the same convention $A=R e^{-w}D^+e^w$ with $w=(\phi\pm i\psi)/2$, by the product rule. This proves invertibility also for nonzero $Z$. Under a boost $A_f=e^{-f/2}A e^{f/2}$ by the spin congruence. The two multiplication factors in (10) cancel the inverse transformation exactly. This even leaves the individual singular values invariant.

**Count.** Set
$$
 T_b=\begin{pmatrix}0&A^\dagger\\ A&0\end{pmatrix},\qquad
 V=\operatorname{diag}(x_-,y_-), \qquad T\le T_b+V.
$$
At $T_b$ the relative strict count is zero. Turn on the chirality term before turning off $Z$, using anticommutation and invertibility, to reach the reference without zero crossings. Along $T_b+sV$ for $0<s\le1$, a zero is equivalent, with multiplicity, to the eigenvalue $-1/s$ of the compact self-adjoint operator
$$
 V^{1/2}T_b^{-1}V^{1/2}
 =\begin{pmatrix}0&\sqrt{x_-}A^{-1}\sqrt{y_-}\\
   \sqrt{y_-}(A^\dagger)^{-1}\sqrt{x_-}&0\end{pmatrix}.
$$
Indeed multiply the kernel equation by $V^{1/2}T_b^{-1}$ and conversely recover the original vector using $-sT_b^{-1}V^{1/2}$. Nonzero paired eigenvalues are plus and minus the singular values of the off-diagonal block. Each crossing moves strictly upwards since $\langle v,Vv\rangle>0$ on a nonzero kernel vector, by invertibility of $T_b$. The strict count consequently falls by the number of singular values **at least** one, including equality at the endpoint. Replacing $T_b+V$ by $T$ can only increase the strict count. This follows by ordered spectral flow on common-gap windows for the bounded nonpositive perturbation, or by differentiating the eigenbranches. Continuous negative parts cause no domain issue since the additions are bounded self-adjoint potentials on a fixed domain. The argument proves
$$
 -\#\{s_j(\sqrt{x_-}A^{-1}\sqrt{y_-})\ge1\}\ \le\ i(0)\ \le\ 0 .
$$
The upper inequality uses the filling. The lower inequality is exact if $x,y\le0$ everywhere. In particular $i(0)=0$ for $\beta<1$.

## 2. Recovering parallel spinors

On a sphere there is one lift. For $i(0)=0$ let $k=\dim\ker T$. The inclusive index is $k$. The Witten problem allowing nonpositive boundary traces therefore has at least $k$ independent solutions, by [the index lemma, §3](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). The integrated identity in [the supporting proof](optical/proof.md) forces each solution to be parallel for $\mathcal D_i=\nabla_i+K_{ij}\sigma_j/2$, with zero energy-density pairing. Its boundary trace lies in $\ker T$. The trace is injective on parallel sections. The count is unchanged by the normal boost, as the kernel is transported by its congruence.

When $k=0$ both signed readings and both residual levels are positive. The latter assertion follows since a zero of a residual gives a nonzero $\mathcal A$-parallel surface section, hence a zero of $T$. Both input matrices, including the fallback in (4), are positive definite. The outer center is strictly positive by $c_*\ge1$. Thus the output is positive definite even if a chart is lost. If $k=1$ the second signed level and the second residual are strictly positive. The scalar fallback uses the **mean** and is positive. In the resolved pair $S_1=0<S_2$ and $b_2>0$, so $q_2>0$. Convex combination gives strictly positive energy. This proves the two implications, including at ties and in the projected regimes. At $b_*=0$ the answer already has positive energy and mass.

One nonzero parallel spinor is everywhere nonzero and cannot have zero density pairing at a point where $\mu>|j|$. Two independent parallel spinors trivialize the rank-two connection. Its curvature is zero. Explicitly in the commutator of $\mathcal D_i,\mathcal D_j$ the Hermitian part is $(\nabla_i K_{jk}-\nabla_j K_{ik})\sigma_k/2$. The skew part is the spin representation of the spatial curvature with the quadratic $K$ terms from $[K_{ik}\sigma_k,K_{j\ell}\sigma_\ell]/4$. Faithfulness gives the flat-ambient Gauss equations (sectional curvature $-K_{ii}K_{jj}+K_{ij}^2$ in an orthonormal plane) and Codazzi. Integrating the resulting flat frame connection and closed solder form on a small simply connected chart gives the claimed local immersion.

## 3. Why strict inequality matters

Take a ball $0\le s\le L\sqrt{2/3}$, $L>0$, with metric $ds^2+r(s)^2\omega$ and time-symmetric data in the static product with time, where
$$
 r(s)=s(1-s^2/L^2).
$$
The center is regular by the odd smooth radial law with derivative one. At the outer boundary $r'=-1$, $r>0$. Everywhere $r''=-6s/L^2$, $|r'|\le1$. The radial and angular Ricci eigenvalues $-2r''/r$ and $(1-r'^2-rr'')/r^2$ are strictly positive, including their center limits. The product has density proportional to half their sum counted with multiplicity, and pressures proportional to each eigenvalue minus that half sum. All three pressures have magnitude strictly smaller than the density. This holds through the boundary by extension to a short collar.

There $x=y=-1$, $Z=0$ and $A$ is the round chiral Dirac block in unit-radius units. Its smallest singular value is one. Thus $\beta=1$ and $i(0)=-2$. The Misner–Sharp mass is $r(1-r'^2)/2=0$. Every rule demanding exact nonnegative spherical matching also on the decreasing-radius side must assign zero mass here. Our energy also vanishes. This is a smooth counterexample to universal mass rigidity **under that calibration**. For the same ball cut slightly inside, on the descending portion with $-1<r'<0$, $\beta=|r'|<1$ and mass is strictly positive. The geometry at the endpoint differs in orientation from an ordinary outward Euclidean ball. This obstruction does not preclude other definitions that relinquish that calibration.
