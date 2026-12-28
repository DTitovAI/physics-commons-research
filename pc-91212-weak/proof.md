# A uniform weak-displacement theorem for mixed Gaussian probes

Denis Titov (DTitovAI) · Physics Commons PC-91212 · Partial result

## 1. Result and scope

Use the mixed model of [PC-91212](https://openrsi.foundation/openrsi-physics/commons/p/PC-091212/).
For $\nu>1$, $0\ne H=H^T\in\mathbb R^{2\times 2}$, $H_m=I_m\otimes H$ and $v_m=\mathbf 1_m\otimes v$, maximize
$$
 2 v_m^T K v_m+\tfrac12\operatorname{tr}[(KH_m)^2],\qquad K=(\nu I+M)^{-1}
$$
over Gaussian seeds $M+i\Omega_m\succeq 0$, including homodyne limits. Denote the maximum by $F_m(\nu,v,H)$ and put $C=F_1(\nu,0,H)$.

**Theorem.** For any compact set $\mathcal P$ of pairs $(\nu,H)$ with $\nu>1$ and $H$ nonscalar there is a number $\delta(\mathcal P)>0$ such that
$$
 \boxed{F_m(\nu,v,H)=(m-1)C+F_1(\nu,\sqrt m\,v,H)}
 \quad\text{if}\quad
 (\nu,H)\in\mathcal P,\quad m\ge 2,\quad
 \lambda:=2\nu m\|v\|^2\le\delta(\mathcal P).
 \tag{1}
$$
The same threshold works for every finite $m$ and every direction of $v$. It works across ties between a homodyne and a finite optimizer for the covariance term, including the traceless tie at $\nu=1+\sqrt2$. For scalar $H$, equality holds at all strengths [Y, Theorem C]. Thus every fixed model $(\nu,H)$ has a weak-total-displacement interval. The argument is nonquantitative. At fixed nonzero $v$, (1) does not apply for arbitrarily large $m$. General intermediate strengths remain open.

**Relation to earlier work.** Concentration and covariance additivity are background [N]. Yu [Y] proved equality above a large-signal threshold and in special families, giving the exact loss identity behind our argument. The two-mode theorem [S] is an input, recalled with a proof in Appendix A. My earlier submission [T] removes one output at even size, proves all sizes for $1<\nu\le2$ and gives further reductions. In particular, reducing to three modes in a homodyne regime still leaves the three-mode comparison. Here we prove equality at the small-signal end for every noise level. The new step is a uniform local reduction of an optimizer to at most two active real modes. It uses a chart at the saturated singular values and an orthogonal symmetry argument. Appendix B certifies the obstruction predicted in [Y, §8(2)] to dropping all but one row of the losses, even within (1).

## 2. Normalized coordinates and exact losses

Work with $\nu K$ and multiply the objective by $\nu^2$. Rotate the one-mode axes and, if necessary, change the sign of $H$ to get
$$
 H=\operatorname{diag}(h_1,h_2),\qquad h_1\ge |h_2|,\qquad
 t=(h_1+h_2)/2,\qquad \tau=(h_1-h_2)/2 .
$$
Thus $t\ge0$, and $\tau>0$ in the nonscalar case. A real mode mixer preserves $H_m$ and the seed class. We may maximize simultaneously over seeds and over real unit mode vectors $e$, with derivative $\sqrt m\,e\otimes v$. Indeed each fixed $e$ gives the same maximum. Write $v/\|v\|=(\cos\varphi,\sin\varphi)$ when $v\ne0$.

It suffices to use pure seeds. Williamson decomposition gives a smaller pure seed, and adding independent Gaussian noise cannot increase Fisher information by conditional expectation of the score. The pure normal form has orthogonal symplectic axes with pairs $z_i,1/z_i$ for $0<z_i\le1$. Include $z_i=0$ by continuity of the precision. Identify mode coordinates with $\zeta=q+ip$. In these axes the two precision eigenvalues are
$$
 a_i+b_i=\frac{\nu}{\nu+z_i},\qquad a_i-b_i=\frac{\nu z_i}{1+\nu z_i}.
$$
Here $0\le b_i\le h:=1/2$ and, writing $s=(\nu^2-1)/(2\nu)$,
$$
 a_i=a(b_i)=\frac{\nu-\sqrt{1+4s^2 b_i^2}}{2s}.
$$
In general $\nu K\zeta=A\zeta+B\bar\zeta$ with
$$
 B=U\operatorname{diag}(b_i)U^T,\qquad
 A=U\operatorname{diag}(a_i)U^*=\frac{\nu I-(I+4s^2BB^*)^{1/2}}{2s}.
$$
The Takagi factorization shows that $B$ ranges over the whole compact ball of complex symmetric matrices of operator norm at most $h$. Set
$$
 D(B)=\Re A+\Re(e^{-2i\varphi}B),\qquad 0\preceq D\preceq I.
$$
This is a real compression of $\nu K$. The score is $Q(B)+\lambda e^TD(B)e$ with covariance part
$$
 Q=(t^2+\tau^2)\sum_i(a_i^2+b_i^2)+4t\tau\Re\operatorname{tr}(AB)
     -2\tau^2(\|\Im A\|_F^2+\|\Im B\|_F^2).
 \tag{2}
$$
Indeed $H_m\zeta=t\zeta+\tau\bar\zeta$, and the real trace of the square of their composition is twice the real part of the complex trace of $(tA+\tau B)^2+(\tau A+tB)\overline{(\tau A+tB)}$. This is [Y, (2)] in normalized units.

Put
$$
 d(b)=(t^2+\tau^2)(a^2+b^2)+4t\tau ab,\qquad C_*=\max_{0\le b\le h}d(b)=\nu^2 C .
$$
The scalar maximum is attained aligned. Using $AB=U\operatorname{diag}(a_i b_i)U^T$ gives the exact nonnegative losses
$$
 mC_*-Q=\sum_i(C_*-d(b_i))
   +8t\tau\sum_i a_i b_i\|\Im U_{:i}\|^2
   +2\tau^2(\|\Im A\|_F^2+\|\Im B\|_F^2).
 \tag{3}
$$
In particular the case $v=0$ follows. At any maximizer of the full objective, (3) is at most $\lambda$ by comparison with a covariance optimizer. If $H$ is scalar, (2) has no penalties and $e^TDe$ is bounded by the largest $a_i+b_i$. Assigning the whole displacement to that mode proves (1) without a threshold.

## 3. Limiting clusters and exact saturation

Suppose (1) fails. Take a sequence of strict violations with $\lambda\downarrow0$, allowing the dimensions to vary. Pass to a subsequence with convergent $\nu,h_1,h_2$ and denote limiting quantities by a subscript $0$. Compactness and the nonscalar assumption give $\tau_0>0$. Take maximizers $(B,e)$ along this sequence. By (3) all $b_i$ approach the set of maxima of $d_0$ uniformly in the index. Also $\|\Im A\|_F+\|\Im B\|_F\to0$.

The possible maxima of $d$ for nonscalar parameters are as follows.

* If $t>0$, put $P=h_1^2>q=h_2^2$. In $z$ coordinates
$$
 d=\tfrac{\nu^2}{2}\left(\frac{P}{(\nu+z)^2}+\frac{qz^2}{(1+\nu z)^2}\right).
$$
For $z>0$ the derivative has the sign of $q/P-R(z)$, with $R=(1+\nu z)^3/[z(\nu+z)^3]$. The sign of $R'$ is that of $2\nu^2-4-\nu(z+1/z)$, strictly increasing on $(0,1)$. Hence there is at most one interior maximum and it has strictly negative second derivative. A tangency at a minimum of $R$ gives no extremum of $d$. The endpoint $z=1$ is excluded by its negative derivative. At $z=0$ the derivative is strictly negative and $db/dz<0$, so $d'(h)>0$ in $b$ coordinates.
* If $t=0$, $d=\tau^2(a^2+b^2)$ is strictly convex as a function of $\sqrt{1+4s^2 b^2}$. The maxima are among $0,h$, with a tie precisely when $2\nu^2/(\nu+1)^2=1$. When $0$ maximizes, the derivative in the square-root variable is strictly negative at the left endpoint, hence $d''(0)<0$ in $b$. Again $d'(h)>0$.

Write $B=X+iY$ with $X,Y$ real symmetric. The singular values of $X$ differ from those of $B$ by at most $\|Y\|_{\rm op}=o(1)$. If $t_0>0$, the $b_i$ stay bounded below, so (3) also implies $\|\Im U\|_F=o(1)$. Then $X$ is positive definite eventually, since $\Re U(\Re U)^T=I-\Im U(\Im U)^T$ and $X=\Re U\operatorname{diag}(b_i)(\Re U)^T-\Im U\operatorname{diag}(b_i)(\Im U)^T$.

After real orthogonal rotation of $B$ and $e$, $X$ is block diagonal by clusters of eigenvalues and
$$
 \|B-B_0\|_{\rm op}=o(1),\qquad B_0=\bigoplus_{j\in J}j I_{m_j}.
$$
The labels in $J$ are a subset of $+h,-h,r$, with absent blocks discarded. Here $r$ denotes the unique possible finite optimum of $d_0$ in $[0,h)$, and $-h$ is possible only for $t_0=0$. There can be three blocks only at the traceless tie with $r=0$. Pass to a subsequence with fixed labels, allowing their multiplicities to vary.

**Saturation.** Every $b_i$ in the cluster near $h$ equals $h$ eventually. Vary just that Takagi radius with $U,e$ fixed. Its $d'$ is bounded below by a positive constant. The derivative of its orientation loss is $o(1)$ since either $t\to0$ or $\|\Im U\|_F\to0$. The derivatives of the two squared imaginary norms are $o(1)$ by their Frobenius smallness and the bounded rank-one derivatives of $A,B$. The derivative of the displacement term is $O(\lambda)$. All bounds are uniform in $i$. At an interior radius this positive derivative contradicts maximality. Consequently the exact multiplicity of the top radius $h$ equals the total size of the two endpoint blocks.

## 4. A chart with bounds independent of the multiplicities

We now work on the slice where $X$ has no entries between different clusters. The optimizer lies on this slice after rotation, and it suffices to compare it with other points on the slice. Keep the saturation multiplicity from §3. For the real symmetric matrix
$$
 M_B=\begin{pmatrix}X&Y\\Y&-X\end{pmatrix}
$$
the spectrum consists of $\pm b_i$ (it represents $\zeta\mapsto B\bar\zeta$). Let $W$ be the $h$-eigenspace of $M_{B_0}$, consisting of the first copy of the $+h$ block and the second copy of the $-h$ block. Write $V=W^\perp$. The complement has a positive gap from $h$ depending only on the limiting labels.

Use free variables $u=(T,Z)$ where $T=X_{rr}-rI$ and $Z$ is $Y$ with the $+,-$ and $-,+$ blocks set to zero. Omit any missing blocks. In $W\oplus V$ coordinates write
$$
 M_B=\begin{pmatrix}hI+R&L(u)\\L(u)^T&N(R,u)\end{pmatrix}.
$$
The symmetric $R$ consists of $X_{++}-hI$, $-X_{--}-hI$, and the omitted block $Y_{+-}$ with its transpose. These variables appear elsewhere only in $N$. In particular $L$ is linear in $u$, and $N$ is affine in $(R,u)$. For small deviations $hI-N$ stays positive. The conditions $hI-M_B\succeq0$ and nullity $\dim W$ are exactly the zero Schur complement
$$
 R=-L(u)G L(u)^T,\qquad G=(hI-N(R,u))^{-1}.
 \tag{4}
$$
With no endpoint blocks this step is empty. With only endpoint blocks the complementary spectrum at the center is $-h$.

Measure $u$ by $\rho=\max(\|T\|_{\rm op},\|Z\|_{\rm op})$, and use $\|u\|_F^2=\|T\|_F^2+\|Z\|_F^2$ for curvature. All linear block maps above have dimension-independent norms for the operator, Frobenius and trace norms. Indeed they are fixed finite sums of compressions, insertions and transposes. On a small fixed operator ball in $R$ the right side of (4) is $O(\rho^2)$ and contracts with constant $O(\rho^2)$ by the resolvent identity. Thus every small $u$ gives a unique small smooth $R(u)$, and conversely all nearby points of the saturated slice arise this way. The domain in $u$ can be taken to be a convex open operator ball of radius independent of the multiplicities. Write $B(u)$ for the resulting matrix.

Here and below the constants may depend on the limiting parameters and labels. To see why no dimension factor enters the curvature, take derivatives along $u+\sigma d$ with $\|d\|_F=1$. Use $\|\cdot\|_1$ for the trace norm. Uniformly on the small ball,
$$
 \|R'\|_F=O(\rho),\qquad
 R''=-2L(d)G_0L(d)^T+E,\qquad \|E\|_1=O(\rho),
 \tag{5}
$$
where $G_0=G(0,0)$. For the first estimate use $G'=GN'G$ in (4). This gives $\|R'\|_F\le C_1\rho+C_1\rho^2(1+\|R'\|_F)$. For the second use $G''=2GN'GN'G+GN''G$. The $N''$ term contributes at most $C_2\rho^2\|R''\|_1$ and can be absorbed. Products of two Frobenius factors are trace class with norm at most the product of the Frobenius norms. Thus the terms with $L(d),G',L(u)$ are $O(\rho)$ in trace norm, those with two $N'$ factors are $O(\rho^2)$, and replacing $G$ by $G_0$ between the two $L(d)$ costs $O(\rho)$. This proves (5).

It follows that $B,B',B''$ differ from their center values by $O(\rho)$ in operator, Frobenius and trace norm respectively, and are bounded in those norms. The same statements hold for $A$ with $O(\rho+|\nu-\nu_0|)$ when comparing to the limiting parameter. Indeed they hold first for $BB^*$ by the product rule. Apply the holomorphic functional calculus on a fixed contour surrounding $[0,h^2]$ away from the square-root cut for all nearby $\nu$. Each first derivative of a resolvent inserts one derivative of $BB^*$ between two resolvents. Each second derivative inserts either a second derivative or two first derivatives. The resolvent identity and the same product bounds give the asserted estimates. In particular the first and second directional derivatives of $D$ are bounded in operator norm, uniformly in $\varphi$.

## 5. Strict concavity and real mode symmetries

Write $Q_0$ for the covariance score at the limiting parameters, evaluated in the current dimension. From (2) or the defining real trace,
$$
 \left|\partial_d^2 Q(B(u))-\left.\partial_d^2 Q_0(B(u))\right|_{u=0}\right|
 \le C_3(\rho+|\nu-\nu_0|+|t-t_0|+|\tau-\tau_0|),\qquad \|d\|_F=1 .
 \tag{6}
$$
In fact every differentiated trace contains either two first derivatives or one second derivative. The remaining factors are bounded in operator norm. Subtract products one factor at a time and use (5). This is the reason one need not estimate the trace of a small operator by its dimension times its norm.

At the center $Q_0=m C_{*,0}$. For a pure $Z$ direction (3) bounds the second derivative above by $-4\tau_0^2\|Z\|_F^2$, since the imaginary part contains $\sigma Z$ on the free blocks. For a pure $T$ direction the chart just varies the real finite block. Its second derivative is $d_0''(r)\|T\|_F^2<0$ for $T\ne0$, by real diagonalization and §3. At $r=0$ use the even extension of $d_0$ since $t_0=0$. The mixed term vanishes because complex conjugation preserves the slice and acts by $(T,Z)\mapsto(T,-Z)$ by uniqueness in (4), preserving $Q_0$.

Consequently, on a sufficiently small fixed ball and eventually along the sequence, for every real unit $e$,
$$
 \mathcal L_e(u)=Q(B(u))+\lambda e^TD(B(u))e,\qquad
 \partial_d^2\mathcal L_e(u)\le -\kappa\|d\|_F^2
 \tag{7}
$$
for some $\kappa>0$ independent of the multiplicities. Here we used (6), the directional bound for $D$ and $\lambda\to0$. Our maximizing $u$ is interior and stationary. In this argument $e$ is held fixed during differentiation.

Let $S$ be any real orthogonal transformation acting separately in the clusters. It acts by conjugation on the free blocks, preserving the ball. Equation (4) is equivariant, so $B(Su)=SB(u)S^T$ and likewise for $D$. If $Se=e$, then $Su$ and $u$ both maximize $\mathcal L_e$. Strict concavity forces $Su=u$. Write $e_j$ for the projection of $e$ to cluster $j$. This invariance leaves at most one active direction in each cluster, along $e_j$ if nonzero. Indeed on the orthogonal complement of that direction all orthogonal transformations act freely. Reflections kill cross blocks, and permutations and sign changes make the restriction a scalar. If $e_j=0$ the entire cluster is of this latter type. Thus in a real output basis $B$ splits into a block on the active directions and scalar dark modes. The same splitting holds for $A$.

## 6. Excluding the third active direction

With at most two clusters the reduction is complete. If there are three, the limiting parameters have $t_0=0,\ \nu_0=1+\sqrt2$. At the center the limiting $D$ has scalar entries
$$
 D_+=\tfrac12+\tfrac12\cos(2\varphi),\qquad
 D_-=\tfrac12-\tfrac12\cos(2\varphi),\qquad D_r=1/\sqrt2 .
$$
At least one endpoint cluster $j$ has $D_j\le1/2$. Since the actual $D$ is $o(1)$ away in operator norm, its top eigenvalue $\eta$ exceeds $\lambda_{\max}(D_{jj})$ by a fixed $c>0$ for large indices. At a simultaneous maximum $De=\eta e$ because $\lambda>0$. Hence
$$
 c\|e_j\|\le \|D_{j,j^c}\|_{\rm op}.
 \tag{8}
$$
A small off-diagonal bound alone would give only smallness. To get exact vanishing, reflect the whole cluster $j$ by $S$, put $e'=Se$ and $u'=Su$. The latter is stationary for $\mathcal L_{e'}$. Apply (7) on the segment joining the two points, with gradients taken for the free Frobenius norm:
$$
 \kappa\|u-u'\|_F
 \le\|\nabla\mathcal L_e(u')-\nabla\mathcal L_{e'}(u')\|_F
 \le C_4\lambda\|e-e'\|=2C_4\lambda\|e_j\|.
$$
The last inequality follows by testing against a unit direction and using the derivative bound for $D$ in §4. On the other hand the same bound and reflection give
$$
 2\|D_{j,j^c}\|_{\rm op}
 =\|D(B(u))-D(B(u'))\|_{\rm op}\le C_5\|u-u'\|_F .
$$
Together with (8) these force $e_j=0$ eventually. The invariance in §5 now splits off the entire cluster.

In all cases at most two active modes remain. Remix these modes by a real orthogonal matrix to put their full displacement on the first one. The other $m-1$ modes are dark. The single-mode bound or the two-mode theorem [S, §2] (Appendix A) bounds the original score by $(m-1)C+F_1(\nu,\sqrt m\,v,H)$ after undoing the normalization. Independent measurements after concentration attain this bound in the compact closure. This contradicts every sufficiently late strict violation and proves (1).


## Appendix A. Two active modes

For completeness here is the two-mode comparison from [S, §2], using also the plane construction of [T, §3]. This part is prior work. Return to **unnormalized** $K$. By approximation take positive seed parameters. Put $c=1/(\nu^2-1)$, $d=c\nu$, $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$ and
$$
 K=\begin{pmatrix}k&Y\\Y^T&r\end{pmatrix},\qquad
 W=dI-K=\begin{pmatrix}w&-Y\\-Y^T&w_2\end{pmatrix}.
$$
Here $Y$ is the real cross block. The precision eigenpairs in §2 divided by $\nu$ show $W>0$ and $W\Omega W=c^2\Omega$, $\Omega=J\oplus J$. Also $W+ic\Omega\succeq0$ by the same pairs. For a single block $k'$ the conditions $k'\succeq0$, $w'=dI-k'>0$, $\det w'=c^2$ characterize the compact one-mode precision set by the reciprocal eigenpairs of $w'/c$ in $[1/\nu,\nu]$.

The block identities give $g=-\det Y=\det w-c^2=\det w_2-c^2\ge0$. If $g=0$, a null vector of $w+icJ$ has independent real and imaginary parts since $w>0$. Positivity of $W+ic\Omega$ forces $Y^T$ to annihilate it, so $Y=0$. Suppose $g>0$. Then
$$
 w_2=g^{-1}Y^T\operatorname{adj}(w)Y
$$
by $wJY+YJw_2=0$. For symmetric $n$ of determinant $-g$ take the two roots $\xi_+>0>\xi_-$ of $\det(w-\xi n)=c^2$. They satisfy $\xi_+\xi_-=-1$. At each root use
$$
 k'=k+\xi n,\qquad r'=r+\xi^{-1}Y^Tn^{-1}Y .
$$
The two complements are positive with determinant $c^2$ since $w-\xi n$ stays positive between the roots and $dI-r'=g^{-1}Y^T\operatorname{adj}(w+\xi^{-1}n)Y$ uses the other root.

Here is the positivity check for the precisions themselves. Define
$$
 T(x)=d\operatorname{tr}x-c,\quad
 \Sigma=k-Yr^{-1}Y^T,\quad
 f(x)=T(x)-\operatorname{tr}(\operatorname{adj}(\Sigma)x)+\det\Sigma.
$$
We have $T(k),T(r)>0$ since each block is a convex mixture of rotated finite one-mode precisions and $T$ equals the determinant on those atoms. As $\det k=T(k)+g$ and $\det r=T(r)+g$,
$$
 f(k)=g^2/\det r-g<0,\qquad f(k')=\det(k'-\Sigma).
$$
Take $\operatorname{tr}(P n)=0$ where $P=T(k)(dI-\operatorname{adj}\Sigma)-d f(k)I>0$ since $0<\Sigma\preceq k<dI$. Then $T(k) f(k')=f(k) T(k')$. If $T(k')<0$, we would have $f(k')>0$. This forces $k'>\Sigma$ or $k'<\Sigma$. The former contradicts $\det k'=T(k')<0$ and the latter contradicts $\det w'=c^2<\det w$. Thus $T(k')\ge0$, giving $k'\succeq0$ since its trace is positive. Also $f(k')\le0$ gives $r'\succeq0$ by
$$
 \det(k-k')\det r'=\det r\,\det(\Sigma-k').
$$
Indeed $\det(k-k')<0$ and the indefinite update leaves a positive direction in $r'$.

Take $k$ dark and $r$ bright. Write $J_i$ for the respective one-mode quadratic objectives, $J_i^*$ for their maxima, and $X_0=YHY^T$. The cross term of the joint score is $\operatorname{tr}(HX_0)$. Give the roots probabilities making their mean zero. Their second moment is one, and the reciprocal roots have the same two moments with the probabilities exchanged. Averaging the two feasible updates separately gives
$$
 J_1^*-J_1(k)\ge\tfrac12\operatorname{tr}[(nH)^2],\qquad
 J_2^*-J_2(r)\ge\tfrac12\operatorname{tr}[(n^{-1}X_0)^2].
$$
The two choices of $n$ may now be independent. Write $n=L n_0 L^T$ with $\det L=1$, $L^TPL$ scalar, and $n_0$ traceless symmetric with eigenvalues $\pm\sqrt g$. Align $n_0$ with $L^THL$ in the first bound and with $L^{-1}X_0L^{-T}$ in the second. Since $n_0^{-1}=n_0/g$, the sum of bounds is
$$
 \tfrac g2\|L^THL\|_F^2+\tfrac1{2g}\|L^{-1}X_0L^{-T}\|_F^2
 \ \ge\ \operatorname{tr}(HX_0).
$$
This proves the comparison, extended by continuity to homodyne limits.

## Appendix B. The single-row loss relaxation is strictly loose

We verify the small-signal obstruction proposed in [Y, §8(2)]. Use normalized units as in §2, with
$$
 \nu=1+\sqrt2,\quad H=\operatorname{diag}(1,-1),\quad
 \alpha=\sqrt2-1,\quad \beta=\sqrt{2\alpha},\quad
 (\cos2\varphi,\sin2\varphi)=(\alpha,\beta),\quad A_0=1/\sqrt2 .
$$
Here $s=1$, $a=(\nu-\sqrt{1+4b^2})/2$, $d=a^2+b^2$, and $C_*=1/2$. With $x^2+y^2=b^2$ the one-mode objective is
$$
 g=d(b)-2y^2+\lambda(a(b)+\alpha x+\beta y).
$$
At $\lambda=0$ the only maxima are the origin and $(\pm h,0)$. For positive $\lambda$ one may take $x\ge0$. Near $(h,0)$ the radial derivative in $b$ at fixed $y$ stays positive. The maximum there lies on the circle and has $y=O(\lambda)$ by comparison with $y=0$. Its value is $1/2+\lambda A_0+\lambda^2\beta^2/8+o(\lambda^2)$. Near zero,
$$
 a=A_0-b^2+O(b^4),\qquad d=1/2-\alpha b^2+O(b^4).
$$
Comparing to the origin gives $b=O(\lambda)$. Maximizing the resulting quadratic in $x,y$ yields the larger second-order coefficient. Compactness excludes other regions, so
$$
 \max g=1/2+\lambda A_0+\lambda^2
 \left(\frac{\alpha}{4}+\frac{\beta^2}{4(2+\alpha)}\right)+o(\lambda^2).
$$

In the relaxation [Y, (3)] take the bright row first, with squared moduli $p=1/16,\ q=15/16$ and phases chosen so $x_i+iy_i=b_i e^{2i\arg U_{1i}}$. Take one homodyne $y_h=\lambda\beta/(4p)$, $x_h=\sqrt{h^2-y_h^2}$ and one finite $x_f=b_f=q\lambda/2,\ y_f=0$. Such a row extends to a unitary for all sufficiently small $\lambda$. Only the imaginary penalty $2(py_h+qy_f)^2$ is kept, and the two $d$ terms enter unweighted. Thus the relaxed value for the pair is
$$
 1+\lambda A_0+\lambda^2(q^2\alpha/4+\beta^2/8)+o(\lambda^2).
$$
Its excess over $1/2+\max g$ has coefficient $\alpha(q^2-2\alpha)/4>0$, since $(1+225/512)^2>2$. Append any number of optimal dark columns of zero bright weight. This preserves the excess. In particular the one-row upper bound is strictly loose for three modes in the regime of (1). This example concerns a relaxation only. Equation (1) shows the actual joint gain is zero there.

## References

- [N] Navarro, Morelli, Sanz and Mehboudi, [On super additivity of Fisher information in fully Gaussian metrology](https://arxiv.org/abs/2512.20534).
- [Y] Huai-Ming Yu, [submission 11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452), [master identity and scalar bounds](https://github.com/hmyuuu/OP/blob/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md).
- [S] [Submission 11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745), [two-mode comparison](https://github.com/sultan11th/physics-commons-research/blob/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md).
- [T] Denis Titov, [submission 12118](https://github.com/OpenRSI-Foundation/physics-commons/issues/12118), [removing a dark output](https://github.com/DTitovAI/physics-commons-research/blob/2ccdd12d51ecc397a4c5c5075c881e1adbe46299/pc-91212/proof.md).
- [Related finite-copy analysis](https://github.com/LUOLINGc325/EDGE-Public/blob/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md), §3.1, for comparison of scope.

