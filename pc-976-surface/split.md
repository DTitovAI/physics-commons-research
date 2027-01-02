# Why one common gain cannot repair the original pair

[Previous calculation](optical/interface.md) · [New response](proof.md) · [Angular diagnostic](residual.py)

Fix $\delta>0$ small. Take the right limit in time first on the strict-DEC tube of [§4](optical/interface.md). In the optical frame the limiting unit sphere has $X=0$, $Z=0$, $Y=(F+\delta zI)/\sqrt{1+\delta^2/3}$, with $z=\cos\theta$ and nonzero smooth trace-free symmetric $F$ of RMS norm one. At time zero the original calibrated reading on the cut is $I/2$. The signed levels at the one-sided limit satisfy $u_{1,2}=1\mp\delta/6+O(\delta^2)$ by compression on the constant pair. The missing step for the mass is a two-sided estimate on the residuals.

Write $\Pi_-=(I-\Gamma)/2$. From $K_T=-h=-Y/2$ in radius units the full derivative is
$$
 \mathcal A_{\delta,a}=\nabla^S_a-Y_{ab}\sigma_b\Pi_-/2 .
$$
Let $C$ denote Clifford contraction, $P=I-C^\dagger C/2$ the projection on its kernel. Then $C\mathcal A_0=D_\omega$ by trace-freeness and symmetry. Consequently
$$
 2\|\mathcal A_0\phi\|^2-\|\phi\|^2
 =\|D_\omega\phi\|^2-\|\phi\|^2+2\|P\mathcal A_0\phi\|^2\ge0 .
$$
Equality requires $D_\omega^2\phi=\phi$. The unit sphere identity $2(\nabla^S)^\dagger\nabla^S=2D_\omega^2-I$ implies $P\nabla^S\phi=0$ there. The term with $F$ is entirely in the kernel of $C$, hence $F_{ab}\sigma_b\Pi_-\phi=0$. Any nonzero real Pauli vector is invertible. Thus $\Pi_-\phi=0$ wherever $F\ne0$. In the Cartesian representation the eigenspace of $D_\omega^2$ at one consists of $\chi+\Gamma\eta$ with constant columns $\chi,\eta$. The relation $\Pi_-(\chi-\eta)=0$ on an open set implies $\chi=\eta$ by subtracting two distinct radial matrices. The equality space is precisely the two-dimensional space $E$ of $(I+\Gamma)\chi$.

The elliptic operator $\mathcal A_0^\dagger\mathcal A_0$ on the compact sphere has a gap above $E$. For unit $\phi$ write $d_0=\|(I-P_E)\phi\|$. The perturbation is multiplication of size $O(\delta)$ annihilating $E$. Thus for fixed $F$,
$$
 \sqrt2\|\mathcal A_\delta\phi\|
 \ge 1+c d_0^2-C_1\delta d_0 \ge 1-C_2\delta^2 .
$$
Testing on $E$ itself gives $1-C_2\delta^2\le v_1\le v_2\le1$, hence $u_1<v_1\le v_2<u_2$.

For any common gain $a\ge1$ in the **old** optical rule this ordering yields $q_1=H_a(u_1)$, $q_2=H_a(v_2)$. The momentum modulus obeys
$$
 \frac{|\mathbf P|}R=\frac{v_2-u_1}{2}\left(a-\frac{u_1+v_2}{2}\right)
 \ge\frac{(1-u_1)^2-(1-v_2)^2}{4}
 =\frac{\delta^2}{144}+O(\delta^3).
$$
For a gain varying along the tube use the lower limit and monotonicity of $H_a(v)-H_a(u)$ in $a$ at $v\ge u$. The same lower bound holds. In particular removing the previous upper ceiling on $a$ cannot restore the correct pair by scalar retuning.

For the previous specific prescription the ceiling is strictly above one at pure shear since $K_T$ is nonzero somewhere. Thus $a=1/d=1+\delta^2/81+O(\delta^3)$ by [the determinant calculation](optical/interface.md). Substitution gives
$$
 q_1=1/2-\delta^2/648+O(\delta^3),\quad q_2=1/2+\delta^2/81+O(\delta^3),
 \qquad m/R=1/2+7\delta^2/1296+O(\delta^3).
$$
This proves a jump of the old mass itself. It concerns the one-sided limit at each fixed sufficiently small $\delta$. The replacement (4) changes the joint response and bounds the error on this tube by a multiple of time, [as shown here](geometry.md). The diagnostic [output](residual.txt) uses two axial sectors. The analytic gap argument covers all sectors.
