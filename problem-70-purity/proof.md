# A two-copy estimate for absolute separability at purity up to $1/(mn-50/49)$

Denis Titov · Independent researcher · 29 December 2026 UTC · AI-assisted mathematical draft

## 1. Statement

Work on $\mathcal H=\mathbb C^m\otimes\mathbb C^n$, $m,n\ge2$, $N=mn$. Write $\Gamma$ for transpose on the first factor and use the Frobenius norm unless another norm is specified. A positive matrix is PPT if its partial transpose is positive semidefinite. APPT requires this after every global unitary conjugation. AS requires separability after every such conjugation. Separability here is membership in the cone of sums of positive product operators.

**Theorem.** If $Z=I-X$ is APPT and $X=X^*$ satisfies $\|X\|_F^2\le 50/49$, then $Z$ is AS. Equivalently the guarantee for trace-one APPT states includes
$$
  \operatorname{Tr}\rho^2\le\frac{1}{N-50/49}.
$$
In a single orientation, PPT suffices under the same norm assumption if each unit product expectation of $Z$ is at least $3/10$.

The first statement improves the sufficient constant $1.01$ in [Zhang, Theorem 1](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/uniform-purity.md) to $50/49$. That paper also has a one-orientation result with a weaker product restriction at its smaller radius. We use Zhang's framework and several of his estimates, rederived below to keep the dependencies explicit. The key change is to take the **off-diagonal block of a two-copy anticommutator at a single eigenvector**. This uses the exterior-square estimate of [Peng](https://doi.org/10.5281/zenodo.25440494) and [Yu](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md) before any replacement by an ordered scalar spectrum. It allows a substantially lower starting eigenvalue. Section 5 certifies the overlap of the two estimates that supply it.

The unbounded-dimension APPT question outside the sufficient range remains open in this work. For example, with $N=9$, the APPT spectrum of $I+2P$ for a pure projector $P$ gives a trace-normalized purity of $17/121>1/(9-50/49)$. Its APPT property follows from the bound $-1/2$ on the smallest eigenvalue of a pure partial transpose. This illustrates a gap in the test.

**A spectrum in the added interval.** In $4\times4$, let $Z$ have eigenvalues $1\pm92/125$ and $1\pm j/1000$ for $1\le j\le7$, all distinct. Put $\rho=Z/16$. In any orientation write $Z=I+(92/125)(P-Q)+E$ with orthogonal pure projectors $P,Q$ and $\|E\|_F^2=280/10^6<1/2500$. For any unit vector, the partial transpose of its projector has spectral diameter at most $s_1^2+s_1s_2\le(1+\sqrt2)/2<5/4$ for its two largest Schmidt amplitudes. Indeed in Schmidt coordinates the eigenvalues are the squared amplitudes and the signed pairwise products. The upper bound is the largest eigenvalue of the two-by-two quadratic form with entries $1,1/2,1/2,0$. The partially transposed projector has Frobenius norm one. Thus the PPT tests give a lower bound $1-(92/125)(5/4)-1/50=3/50>0$ in every orientation. With $r=\|Z-I\|_F^2=135459/125000$,
$$
 1.01 < 16-1/\operatorname{Tr}\rho^2=\frac{16r}{16+r}=\frac{2167344}{2135459}<50/49.
$$
This separates the two sufficient purity tests. Other separability criteria may cover this spectrum as well.

## 2. Reduction to a matrix approximation

Call a Hermitian matrix $W$ block positive if it has nonnegative product expectations. For any unit vectors $i,j$ on the first side write $W_{ij}=(\langle i|\otimes I)W(|j\rangle\otimes I)$, $r_i=\operatorname{Tr} W_{ii}$. Then
$$
 \|W_{ij}\|_F\le\|W_{ij}\|_1\le\sqrt{r_i r_j}. \tag{1}
$$
Here the subscript 1 denotes trace norm. On each basis vector $v$ of the second side the scalar compression is positive, so $|v^*W_{ij}v|^2\le(v^*W_{ii}v)(v^*W_{jj}v)$. Sum in an eigenbasis of an arbitrary unitary, apply Cauchy–Schwarz and use trace-norm duality. Homogeneity gives the same inequality on arbitrary input vectors. Squaring and summing yields $\|W\|_F\le\operatorname{Tr}W$. This argument also works on either factor of any local compression.

Normalize nonzero $W$ to trace one. Write
$$
 d=1-\|W\|_F^2,\quad D=1/50,\quad
 p=\max_{\text{unit product }u} u^*Wu .
$$
Both parameters are invariant under $\Gamma$. Put $\mathcal L=\{UQ^\Gamma U^*:Q\text{ a pure unit projector},\ U\text{ unitary}\}$. This includes every pure projector. We prove the following estimate for $0\le d\le D$.

* When $p\le4/5$, either $W$ or $W^\Gamma$ is within $5d/2$ of a pure projector.
* When $p>4/5$, $W$ is within $5d/2$ of some $L\in\mathcal L$.

Here and below “within” includes the endpoint. To deduce the theorem put $e=1/49$. If $\operatorname{Tr} WX>1$, Cauchy–Schwarz gives $d<e/(1+e)=D$, and $\|X-W\|_F^2<e-d$. With $L$ given above, $C=5/2$, we have
$$
 \operatorname{Tr}[(W-L)X]\le
 \tfrac12d\big[C^2d-1+2C\sqrt{e-d}\big]\le0.
$$
Indeed $\operatorname{Tr}[(W-L)W]=(\|W-L\|_F^2-d)/2$. The bracket decreases on $[0,e]$ since $C\sqrt e<1$ and is negative at zero. But APPT gives $\operatorname{Tr} LX\le1$, a contradiction. The separable cone is closed by compactness of its trace-one base and its dual consists exactly of the block-positive matrices. Thus $Z$ is separable. Apply the argument to all conjugates. Minimizing $\|I-s\rho\|_F^2$ over $s>0$ gives $N-1/\operatorname{Tr}\rho^2$.

For ordinary PPT the same argument applies when $p\le4/5$ since the approximation uses no global rotation. Otherwise let $x$ be the expectation of $X$ on the product maximizing $W$. Then $x\le7/10$. Projection off that product projector gives
$$
 \operatorname{Tr}WX\le px+\sqrt{1-p^2}\sqrt{50/49-x^2}
 \le (4/5)(7/10)+(3/5)\sqrt{50/49-49/100}<1 .
$$
For fixed $p$ the maximum is at the right endpoint since $x<p\sqrt{50/49}$. At $x=7/10$ the expression decreases with $p$ in this range.

## 3. An estimate retaining the eigenvector

For either orientation write $H,K$ for the marginals of $W$. The marginals of $W^2$ are bounded above by $H,K$ by summing (1) on all columns for an arbitrary first row. For $p_*\ge p$, $p_*>0$, we will use
$$
 \max(\operatorname{Tr}H^2,\operatorname{Tr}K^2)\le p+d,\qquad
 \max(\|H\|_{\rm op},\|K\|_{\rm op})\le P=p_*+D/(2p_*). \tag{2}
$$
In an eigenbasis of $H$, the diagonal deficits $r_i^2-\|W_{ii}\|_F^2$ sum to at most $d$ by (1). Since $0\preceq W_{ii}\preceq pI$ this proves the purity estimate. For $r_i\ge p_*$ the deficit is at least $2p_*(r_i-p_*)$ by packing the trace into eigenvalues at most $p_*$ when $r_i\le2p_*$. For $r_i\ge2p_*$ use $\|W_{ii}\|_F^2\le p_*r_i$. Interchange the factors for $K$.

Let $U=(W\otimes W)|_{\wedge^2\mathcal H}$ and let $R$ swap just the first local factors on this space. It is a self-adjoint unitary. The two-copy bound is
$$
 \|UR+RU\|_F^2\le2d^2 . \tag{3}
$$
For completeness, write $K_\pm$ for the two diagonal compressions of $U$ in the eigenspaces of $R$. For independent standard complex Gaussian vectors $u,v$ in the first space let $T=W_{uv}$ and $f=r_u r_v-\|T\|_F^2$. By (1) the singular values of $T$ give $f\ge2\|\wedge^2 T\|_F$. In the product coordinates $u\otimes\bar v$, the form $f$ is represented by
$$
 \mathcal D_{ij,kl}=H_{ik}H_{lj}-\operatorname{Tr}(W_{ij}W_{kl}^*).
$$
It is block positive with trace $d$. Both marginals are positive with trace $d$. Thus $\|\mathcal D\|_F\le d$ by (1), and the Gaussian second moment gives $\mathbb E f^2\le4d^2$ by adding the squared trace, two squared marginal norms and squared matrix norm. Compress $K_+$ between $u^{\otimes2}$ and $v^{\otimes2}$ on the symmetric first factor. The result on the antisymmetric second factor is $\wedge^2 T$. Each symmetric Gaussian moment is twice the identity there, so $4\|K_+\|_F^2=\mathbb E\|\wedge^2 T\|_F^2\le d^2$. The exchanged calculation gives the same bound on $K_-$. Since $UR+RU$ has diagonal blocks $\pm2K_\pm$ and zero other blocks in this decomposition, (3) follows.

Now take the larger top eigenvalue $\lambda$ of $W,W^\Gamma$ and use the orientation attaining it throughout this step. Write $W=\lambda Q+Y$, $Q=\psi\psi^*$ for a unit eigenvector, $Y\psi=0$, $y=\|Y\|_F$. If $h$ is the largest squared Schmidt coefficient of $\psi$, (2) and the marginal bound for $W^2$ give $h\le P/\lambda^2$. We claim
$$
 \boxed{\quad y\big(\lambda\sqrt{1-h^2}-y/\sqrt2\big)\le d .\quad} \tag{4}
$$

Split the exterior square into $\psi\wedge\psi^\perp$ and $\wedge^2\psi^\perp$. The diagonal blocks of $U$ are $\lambda Y|_{\psi^\perp}$ and $\wedge^2(Y|_{\psi^\perp})$, and $U$ has zero cross blocks. In the first summand the compression $R_{11}$ is the compression of $H_Q\otimes I-I\otimes K_Q$ to $\psi^\perp$, for the two marginals of $Q$. Indeed insert $(\psi\otimes x-x\otimes\psi)/\sqrt2$ and the analogous vector for a second input, and use that the full swap times $R$ is the second local swap. Both positive terms lie between zero and $hI$, so $\|R_{11}\|_{\rm op}\le h$. With $B=R_{21}$ this implies $B^*B\succeq(1-h^2)I$. The two off-diagonal blocks of (3) are adjoints. Hence
$$
 d\ge\|\lambda BY+(\wedge^2 Y)B\|_F
 \ge\lambda\sqrt{1-h^2}\,y-\|\wedge^2Y\|_F .
$$
Finally $\|\wedge^2Y\|_F^2=(y^4-\operatorname{Tr}Y^4)/2$. This proves (4) even for a multiple top eigenvalue.

For $p\le4/5$, Sections 4–5 below supply $L\le\lambda$ and $P$ as in (2) with
$$
 L\ge0.65,\qquad B_0=\sqrt{L^2-P^2/L^2}\ge0.48,\qquad
 B_0-\sqrt{(1-L^2)/2}\ge0.038 . \tag{5}
$$
Since $y^2\le1-L^2$, (4) first yields $y\le D/0.038$. In $y(0.48-y/\sqrt2)\le D$, successively inserting the previous bound in the parenthesis gives $y\le0.19,0.06,0.046$. Now $y\le2.3d$ by (4). Consequently
$$
 \|W-Q\|_F^2=y^2+(1-\lambda)^2,\qquad
 1-\lambda=(d+y^2)/(1+\lambda),
$$
giving the claimed $5d/2$ bound. In particular no division by $d$ at zero is needed.

## 4. A starting eigenvalue when $p\le0.11$

We give the cubic step of [Zhang, Section 2](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/en/frobenius.md) with the present constants. Put $T=1-d$, $S=\operatorname{Tr} W^3+\operatorname{Tr}[(W^\Gamma)^3]$. For a standard complex Gaussian $g$ on the first side let $M=W_{gg}\succeq0$. Nonnegativity of its third elementary symmetric function gives $2\operatorname{Tr}M^3\ge3(\operatorname{Tr}M)\operatorname{Tr}M^2-(\operatorname{Tr}M)^3$. Contracting three coordinates with their conjugates in the six permutations yields
$$
\begin{aligned}
 \mathbb E\operatorname{Tr} M^3
 &=\operatorname{Tr} K^3+3\operatorname{Tr}[(I\otimes K)W^2]+S,\\
 \mathbb E[(\operatorname{Tr}M)\operatorname{Tr} M^2]
 &=\operatorname{Tr}K^2+T+2\operatorname{Tr}[(H\otimes K)W]+2\operatorname{Tr}[(H\otimes I)W^2],\\
 \mathbb E(\operatorname{Tr}M)^3&=1+3\operatorname{Tr}H^2+2\operatorname{Tr}H^3.
\end{aligned}
$$
Add the version with the factors exchanged. The $W^2$ terms with local weights cancel. The product expectation term is nonnegative, so
$$
 S\ge(3T-1)/2-\operatorname{Tr}H^3-\operatorname{Tr}K^3 .
$$
Put $s$ equal to the sum of the cubes of the positive eigenvalues in both orientations, $C=W_+^2$ and $F=((W^\Gamma)_+)^2$. Then
$$
 s=\operatorname{Tr}[W(C+F^\Gamma)],\qquad
 s^2\le T(\lambda s+2\operatorname{Tr}K^2).
$$
Indeed $\operatorname{Tr}(C^2+F^2)\le\lambda s$. For rank-one positive terms $uu^*,vv^*$ the absolute pairing after partial transpose is at most $\sum_{ij}|\langle u_i,v_j\rangle|^2$ by Cauchy–Schwarz on the two row indices. Summing the rank-one terms gives $|\operatorname{Tr}(CF^\Gamma)|\le\operatorname{Tr}[(\operatorname{Tr}_A C)(\operatorname{Tr}_A F)]\le\operatorname{Tr}K^2$ by the marginal bound on squares.

Take $p_*=0.11$, $P=p_*+D/(2p_*)$, $\mu=p_*+D$. Then $s\ge S\ge s_0=1-3D/2-2P\mu>0$. Also $s/T\ge 3/2-(1/2+2P\mu)/(1-D)=s_0/(1-D)$. Hence $\lambda\ge L=s_0/(1-D)-2\mu/s_0$. This gives (5), with $L>0.653$.

## 5. Product coordinates and an exact covering

We use the estimates in [Zhang, Sections 4–5](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/uniform-purity.md) and [his reciprocal scale argument](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/hyperplane-sharp.md). Choose coordinates with $00$ attaining $p$. A local change of orthonormal coordinates preserves the two spectra. Denote the first direction by 0 and its orthogonal complement by 1 on each side. In order $00,01,10,11$, separate maximization in each factor gives the two zero blocks in
$$
 W=\begin{pmatrix}p&0&0&v^*\\0&B&J&E\\0&J^*&A&F\\v&E^*&F^*&C\end{pmatrix}.
$$
Here $A,B\succeq0$, and $C$ is block positive. Put $\alpha=\operatorname{Tr} A,\ \beta=\operatorname{Tr} B,\ m_0=\alpha+\beta,\ \gamma=1-p-m_0,\ d_C=\gamma^2-\|C\|_F^2$. In this section use the orientation making $a=\|v\|\ge b=\|J\|_F$, since partial transpose exchanges the norms. It preserves the individual norms of $E,F$ and the relevant traces. The orientation giving the global largest eigenvalue in Section 3 may be different.

The diagonal row at 0 has squared norm deficit at least $2p\beta$. On the remaining rows, retaining the $11$ deficit after a column split gives $d\ge2p\beta+d_C$. The same argument with columns first gives $d\ge2p\alpha+d_C$. Moreover $\|E\|_F^2\le\beta\gamma,\ \|F\|_F^2\le\alpha\gamma$ by (1) on the corresponding compressions. Expanding the squared norm now gives
$$
 d_C\le d-pm_0,\qquad m_0\le d/p,\qquad
 a^2+b^2\ge p(1-p)-d/2. \tag{6}
$$
Test the matrix on $(s|0\rangle+u)\otimes(t|0\rangle+w')$ with $z=u\otimes w'$ in block 11. Average the simultaneous changes $(s,t)\mapsto(-s,-t)$, choose their two phases to make both surviving cross terms negative, then minimize after division by $2|st|$ over the ratio and product of the moduli. We get
$$
 |v^*z|+|{w'}^*Ju|\le\sqrt{p C(z)}+\sqrt{A(u)B(w')},\qquad C(z)=z^*Cz
$$
and similarly for other quadratic forms. In a product basis we can arrange $|v^*z|/a=|{w'}^*Ju|/b$ termwise when $ab>0$. Sum the difference of their squared normalized values over any basis of $w'$. The resulting traceless Hermitian form in $u$ has a basis of zero diagonal by Fourier mixing its eigenbasis. For each such $u$ use the same construction on $w'$ separately. The resulting vectors form an orthonormal product basis. The Euclidean triangle inequality gives, including the zero cases,
$$
 a+b\le\sqrt{p\gamma}+\sqrt{\alpha\beta}\le\sqrt{p(1-p-m_0)}+m_0/2. \tag{7}
$$

For $a>0$ set $e_0=v/a$, $w=a^2/p$, $x=a/p$, $q=2x\sqrt{\alpha\beta}$, $Z_0=C-we_0e_0^*$, $G=\gamma-w+q$, $c_*=e_0^*Ce_0$. The estimates needed are
$$
\begin{aligned}
 \|E\|_F^2+\|F\|_F^2&\le2m_0G,\qquad \|Z_0\|_F\le\gamma-w+2q,\\
 (2w-q)(\gamma-c_*)&\le d_C+q[2(\gamma-w)+q]. \tag{8}
\end{aligned}
$$

Here are details of the scale argument. In the product test put $c=v^*z/p$, $t=-c/s$. The constant part becomes $Z_0(z)$, and the remaining diagonal terms are $|s|^2B(w')+|c/s|^2 A(u)$. Set $g(z)=Z_0(z)+2|c|\sqrt{A(u)B(w')}$. Averaging the signs and then minimizing shows $2|c\,{w'}^*Ju|\le g(z)$. With $e'={w'}^*Ez,\ f'=u^*Fz$, choose the phase of $s$ of modulus $R$ minimizing the first harmonic, bounding the second harmonic by $g(z)$. Thus
$$
 2|R e'-c\bar f'/R|\le 2g(z)+(R\sqrt{B(w')}-|c|\sqrt{A(u)}/R)^2.
$$
For $R>R'>0$ with $RR'=|c|\sqrt{A(u)/B(w')}$ the two right sides coincide. Multiply the expressions inside the moduli by $R,R'$ respectively, subtract, and divide by $R+R'$. Optimizing the difference $R-R'$ gives $|e'|^2\le2B(w')g(z)$. If $B(w')=0$ use $R\to\infty$. If $|c|^2A(u)=0$ use $R\to0$ first to conclude $c\bar f'=0$. The corresponding estimate holds for $F$ by exchange.

For $\theta>0$ the matrix $R_\theta=Z_0+\theta e_0e_0^*+S$, $S=(x^2/\theta) A\otimes B$, has product expectations at least $g(z)$. Its trace is minimized at $\theta=q/2$, or in the limit at zero if $q=0$. The infimum is $G$. For fixed $u$, sum the estimate for $|e'|$ in an eigenbasis of an arbitrary unitary on the second space. Trace-norm duality as in (1) bounds the squared Frobenius norm of $w'\mapsto E(u\otimes w')$ by $2\beta$ times the trace of the compression of $R_\theta$ at $u$. Summing in $u$ and minimizing gives $\|E\|_F^2\le2\beta G$, and similarly $\|F\|_F^2\le2\alpha G$. The triangle inequality gives $\|Z_0\|_F\le G+q$. Expanding the square of $Z_0=R_\theta-\theta e_0e_0^*-S$, use $\operatorname{Tr}(R_\theta S)\ge0$ by separability of $S$, $\|R_\theta\|_F\le\operatorname{Tr}R_\theta$ and $\|S\|_F\le\operatorname{Tr}S$. At the minimizing scale $\operatorname{Tr}S=\theta$ this yields $\|Z_0\|_F^2\le G^2-q(c_*-w)$, also by a limit when $q=0$. Substituting $\|Z_0\|_F^2=\gamma^2-d_C-2wc_*+w^2$ proves (8).

### Exact scalar certificate on $0.11\le p\le0.8$

Use a closed interval $[l,r]$, $M=D/l$, $z_0=\min(l(1-l),r(1-r))-D/2$. Let $U_0$ bound (7) from above. If $2r+M\le1$ use $\sqrt{r(1-l-M)}+M/2$ since the last expression of (7) increases up to $m_0=1-2p$. If $l\ge1/2$ use $\sqrt{l(1-l)}$ by monotonicity. Otherwise $1/2$ works by the arithmetic-geometric mean inequality. Then
$$
 J_0=(U_0^2-z_0)/2\ge ab,\qquad
 w\ge w_0=\frac{z_0+\sqrt{z_0^2-4J_0^2}}{2r}.
$$
This uses $0\le2J_0<z_0$ and $a\ge b$, so in particular $a>0$. The certificate rounds $w_0$ down. Take $X_0\ge\sqrt{w_0/l}$. Check $MX_0\le w_0$ and $w_0\le1-l\le2w_0$. Now $2w-q\ge2w_0-MX_0>0$ by monotonicity of $2w-M\sqrt{w/l}$. The right side of (8) is convex in $q$ on $[0,m_0\sqrt{w/p}]$. At the upper endpoint the derivative of the quadratic term with respect to $w$ has the sign of $\gamma+m_0\sqrt{w/p}-3w$ when $m_0>0$. This is nonpositive for $w\ge w_0$ since $\gamma\le2w_0$ and $M\sqrt{w/l}\le w$. Evaluate at $w_0$ and expand in $m_0$. With $(t)_+=\max(t,0)$ we get
$$
 \gamma-c_*\le\Delta=
 \frac{D+\left[M(2X_0(1-l-w_0)-l)+M^2(X_0(X_0-2))_+\right]_+}{2w_0-MX_0}.
$$
Indeed the linear coefficient is bounded by $2X_0(1-l-w_0)-l$ using $d_C\le D-lm_0$. The quadratic coefficient is bounded by $(X_0(X_0-2))_+$, leaving a convex upper bound whose maximum occurs at an endpoint. The endpoint $q=0$ is covered as well.

Compress to $00,e_0$. Testing a nonnegative top eigenvector of the entrywise lower matrix with diagonal $l,c_0=1-r-M-\Delta$ and off-diagonal $\sqrt{lw_0}$ gives
$$
 \lambda\ge L=\tfrac12\left[l+c_0+\sqrt{(l-c_0)^2+4lw_0}\right].
$$
For (2) use $P=r+D/(2l)$. The [certificate](certify.py) bisects only if a bound fails, with a mandatory depth limit. It verifies all these inequalities and (5) on 29 closed intervals with rational endpoints, including their overlaps at common endpoints. Every square root is enclosed by integer squaring with grid $10^{-10}$. This is an exhaustive rational calculation.

## 6. Product expectation above $4/5$

Use the rotation in [Zhang, Section 7](https://github.com/mxym/math/blob/7a8faab49bf89b25d6fddb206073fb2719396c99/research/appt-purity-finite-dimensions/uniform-purity.md) with a support-sensitive cost. In the orientation of the larger cross block (6)–(7) give
$$
 m_0\le 1.25d,\quad a+b\le\sqrt{p(1-p)}\le0.4,\quad ab\le d/4,\quad x\le0.5 .
$$
Since $b^2\le ab$,
$$
 \gamma-w+2q\le(d/2+b^2)/p+(2x-1)m_0\le(15/16)d.
$$
We also retain $G\le(15/16)d-m_0/2$, since the coefficient of $m_0$ for $G$ is $x-1$. Thus (8) bounds $\|C-vv^*/p\|_F$ in this orientation by $(15/16)d$, and $\|E\|_F^2+\|F\|_F^2\le2m_0((15/16)d-m_0/2)$. If $a=0$, then $1-p\le d/(2p)$ by (6), so the same conclusions follow from the elementary block bounds.

Return to the original orientation, write $v_1$ and $w_1$ for the $11,00$ vectors of $W$ and $W^\Gamma$, and $a_1,b_1$ for their lengths. They are $a,b$ in either order. Set
$$
 k=p+a_1^2/p,\qquad
 \chi=\sqrt p\,|00\rangle+v_1/\sqrt p,\qquad
 \xi=\sqrt k\,|00\rangle+w_1/\sqrt k .
$$
Rotate $00$ into $\chi/\sqrt k$ by a real plane rotation $V$ using the direction $v_1/a_1$ and fixing the orthogonal complement. For $a_1=0$ use the identity. Put
$$
 D_0=V(\xi\xi^*)^\Gamma V^*,\qquad S=(w_1w_1^*)^\Gamma/k,\qquad
 D_1=D_0-VSV^*+S .
$$
The $00$ term becomes $\chi\chi^*$ and the cross term is exactly the $01,10$ block of $W$ and its adjoint, fixed by $V$. The remaining $11$ error for $D_1$ is at most
$$
 (15/16)d+b^2/p+a^2b^2/(p^2 k)\le1.26d.
$$
Here the first term comes from (8) in the selected orientation, transposed back if necessary. The smaller square costs at most $b^2/p$ and changing the denominator from $p$ to $k$ costs $a_1^2b_1^2/(p^2 k)$. Thus
$$
 \|W-D_1\|_F^2\le m_0^2+4m_0((15/16)d-m_0/2)+(1.26d)^2\le (2.18d)^2 .
$$
For the last estimate, $-m_0^2+(15/4)m_0d$ increases up to $1.25d$ on the allowed interval. The compression of $V$ to block 11 is diagonal in a suitable basis with entries between $\sqrt{p/k}$ and 1. Hence $\operatorname{Tr}(SVSV^*)\ge(p/k)\|S\|_F^2$ by expansion in this basis. Consequently
$$
 \|D_0-D_1\|_F\le \sqrt{2(1-p/k)}\, b_1^2/k
 =\sqrt2\,a_1b_1^2/(k\sqrt{pk})\le0.222d.
$$
The mass $r=\|\xi\|^2$ satisfies
$$
 0\le 1-r=1-p-(a^2+b^2)/p+a^2 b^2/(p^2 k)\le0.63d .
$$
For $L=D_0/r\in\mathcal L$ retain the normalization identity
$$
 r\|W-L\|_F^2=\|W-D_0\|_F^2-(1-r)(1-r-d)
 \le (2.402d)^2+d^2/4 .
$$
Since $r\ge1-0.63/50$ this proves $\|W-L\|_F\le(5/2)d$. This completes the approximation and the theorem. All finite decimals here stand for rationals.

## 7. Beyond the unconditional guarantee under APPT

**Necessary window for detection.** If $I-X$ is APPT with $\|X\|_F^2\le26/25$, every trace-one block-positive $W$ strictly detecting $I-X$ must satisfy
$$
 25/26<\operatorname{Tr}W^2<49/50 .
$$
The lower inequality is Cauchy–Schwarz. For the upper, repeat Section 2 with $e=1/25$ and $C=5/2$. The bracket is now zero at $d=0$ and decreases thereafter. Hence $d\le1/50$ is still impossible for a strict detector. This does not establish separability up to $26/25$.

## 8. What remains

The compression (4) controls the remainder on the small branch of a quadratic. It cannot select this branch without a sufficiently large eigenvalue and control of its Schmidt vector. For example the block-positive matrix $W=I/9$ on two qutrits has $d=8/9$ and $\lambda=1/9$. No uniform starting inequality (5) applies to all witnesses. This example cannot detect entanglement. Removing the restriction would require control specifically for possible strict detectors or a different argument. The scalar certificate and matrix diagnostics do not formalize the full operator proof in Lean.
