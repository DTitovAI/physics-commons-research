# A finite robust separation in dimension two by three

Use the definitions and constants of [proof.md](proof.md). In particular set $\gamma=\gamma_*$. Let $p=1/5000$, $\rho_p=(1-p)\rho_0+pI_6/6$ and $D=I_3+C_{e_3}$. Write $D$ also for the operator acting on Bob only.

**Claim.** Every density matrix $\omega$ with
$$
       \|\omega-D\rho_pD/2\|_1\le 1/200000                         \tag{2}
$$
has full rank and two nonmaximally mixed marginals. It has a common hidden-state ensemble for every projective measurement on Alice, yet the explicit list below of at most 5,184 projective and 4,500 trine settings cannot have one. The norm in (2) is the full trace norm. No detection postselection on Alice is involved.

## 1. A linear inequality without a saturation hypothesis

Start with a continuous average of two scores. Take 32 times the uniform-axis mean of the sign-spin correlation and add the Haar mean of the rotated trine score of the main proof. For a hidden state the first term is bounded by $16r$ where $r$ is its mean spin length. The second is bounded by the mean over frames of the largest of its three scores. This sum of upper bounds is convex in the state, so it suffices to bound it on pure qutrits.

Up to phase a unit vector can be written $a u+i b v$ for orthonormal real vectors $u,v$, $a^2+b^2=1$, $a\ge b\ge0$, by making real and imaginary parts orthogonal. Put $n=u\times v$. Its mean spin is $rn$ with $r=2ab$. Its real density matrix part is
$$
 (I-nn^{\mathsf T})/2+\sqrt{1-r^2}(uu^{\mathsf T}-vv^{\mathsf T})/2.
$$
This representation also works at $r=0$. Relative to the coherent scores $f_i$ at $n$ the change of the linear term costs at most $1-r$ in the maximum. The remaining change $d_i$ has mean zero under a uniform transverse rotation about $n$. Conditional on the coordinates of $n$ in the random trine frame, the transverse angle is uniform. For each pair, $d_i-d_j$ is a sinusoid in twice this angle of amplitude at most
$$
 A=2\sqrt3\gamma\sqrt{1-r^2}.
$$
Indeed the difference of the two planar matrices $u_i u_i^{\mathsf T}-v_i v_i^{\mathsf T}$ and $u_j u_j^{\mathsf T}-v_j v_j^{\mathsf T}$ has eigenvalues $\pm\sqrt3,0$. Contraction with the rotating traceless matrix in the display above gives the assertion.

Start with the coherent winner. The average of its perturbation vanishes. Any gain from changing winner is bounded by summing, over the three unordered pairs, the positive part of the perturbation of the lower score relative to the higher minus the old gap. For each pair, write $z$ for the projection on the remaining trine axis. It is uniform on $[-1,1]$. The old gap is
$$
 B(z)|\cos\phi|,\qquad B(z)=\sqrt3|1+2\gamma z|\sqrt{1-z^2},
$$
since $x_i+x_j=-z$ and the difference of their axes is perpendicular to the remaining axis. Conditional on $z$, $\phi$ is uniform. The transverse-averaged positive part increases with the sinusoid's amplitude, so we may use an independent uniform angle $\theta$ with amplitude $A$. At fixed $z$ the gain is bounded both by $A/\pi$ and by $A^2/(8B(z))$. For the second bound use
$\Pr(|\cos\phi|\le t)\le t$ for $t\ge0$. Integrating this bound up to $A(\cos\theta)_+$ and using $\mathbb E[(\cos\theta)_+^2]=1/4$ gives the factor $1/8$.

Put $e=1/64$. With respect to the normalized $z$ law, the strip $|z+k|<e$ has mass $e$, and
$$
 \mathbb E\frac{\mathbf1_{\{|z+k|\ge e\}}}{B(z)}
 =\frac{1}{4\sqrt3\gamma h}
    \log\left(\frac{a_0+t_-}{a_0-t_-}
              \frac{t_++a_0}{t_+-a_0}\right)<3.                 \tag{3}
$$
Here $t(z)=\sqrt{(1+z)/(1-z)}$, $a_0=t(-k)$ and $t_\pm=t(-k\pm e)$. This follows by substituting $t$ in the integral on the two intervals. For example $0.3545<a_0<0.3547$, $0.3404<t_-<0.3406$ and $0.3683<t_+<0.3685$. Each ratio is below 54, $\log54<4$, and $4\sqrt3\gamma h>8/3$.

Set $w=1-r$. Since $A^2\le 24\gamma^2 w<10w$ for positive $w$, the upper bound on the two scores is at most
$$
 16+S_*-15w+3\left(\frac{\sqrt{10w}}{64\pi}+\frac{30w}{8}\right)
 \le 16+S_*+\frac1{6000}=:H.
$$
For the last step maximize the quadratic in $\sqrt w$. This proof bounds every hidden qutrit state and does not assume a particular ensemble.

## 2. Finite settings

Use the following partitions with the usual rotation matrices. For each cell the **setting** is its angular midpoint. The **operators for scoring** are the integrals over that whole cell of the continuous operators, including the probability weights. These integrals specify ordinary, fixed Hermitian matrices.

* For the sphere use $n=R_z(\alpha)R_y(\beta)e_3$ with $2M$ equal bins on $[0,2\pi)$ for $\alpha$ and $M$ equal bins on $[0,\pi]$ for $\beta$, $M=72$. Use Alice's projective measurement along the midpoint axis, and score sign $a$ with $32a\int_{\rm cell}J_n\,d\Omega/(4\pi)$. Antipodal cells use the same measurement with reversed labels, so there are only $M^2$ settings.
* For the trines start with the equatorial trine containing $e_1$ and apply $R_z(\alpha)R_y(\beta)R_z(\xi)$. Use $2m,m,2m/3$ bins of width $\pi/m$ on $[0,2\pi),[0,\pi],[0,2\pi/3)$ respectively, $m=15$. Take the sharp trine $\eta=1$ at the midpoint. Score outcome $i$ with $\int_{\rm cell}F_i\,dR$, using normalized density $3\sin\beta/(8\pi^2)$. Cyclic relabeling implements the other two thirds of the full rotation group.

For any state the maximum of the integrated scores is at most the integral of the maximum. This proves the same bound $H$ for the finite list. In particular the continuous argument integrated scalar upper bounds only.

For $\rho_0$ the score contribution of a representative axis tested against a cell axis is half their dot product, before the factor 32. For the trine it is half the average of the three corresponding dot products. This uses trace orthogonality of the quadratic terms. For bin width $b$, an azimuth difference from the midpoint has mean cosine at least $1-b^2/24$ and zero mean sine. A polar difference weighted by $\sin\beta$ has mean cosine at least as large. Indeed its symmetric density after folding is proportional to $\cos t$ on $[0,b/2]$ and hence favours the smaller errors. For the dot products, first average the outside azimuthal rotation, replacing it by its midpoint with loss at most $b^2/24$ by the operator norm of the averaged difference. For trines do the same with the independent rightmost rotation. The remaining polar rotation gives a dot product at least the cosine of the polar difference, since the two vectors now differ by just this rotation. Thus for $\rho_p$ the finite score is at least
$$
 Q=(1-p)\left(\frac{33}{2}
      -\frac{32\pi^2}{24M^2}-\frac{\pi^2}{16m^2}\right).
$$
The maximally mixed part has zero score. In particular $Q-H>7/10000$ using $S_*<0.490524$ and $\pi<22/7$. The integral operators are part of the specification. Rounding them independently would require an error allowance.

## 3. A ball of asymmetric states

Since $D$ has eigenvalues $2,1,1$, the normalizing trace is 2. At the centre of (2) Bob has spectrum $(2/3,1/6,1/6)$ and Alice has marginal $I/2-3(1-p)\sigma_3/16$. Both stay nonuniform by trace contraction. The least eigenvalue is at least $1/48$ before perturbing. To test the unnormalized matrix $2D^{-1}\omega D^{-1}=\rho_p+\Delta$ we have $\|\Delta\|_1\le 1/100000$. An invertible Bob filter gives an equivalence between hidden-state models before and after filtering for Alice's specified measurements. The score bound is homogeneous, so the constraint on this matrix would be score at most $H\operatorname{tr}(\rho_p+\Delta)$. The norm of the score operator is at most $32+1+2\gamma$. For each measurement, sum its positive effects against the signed scoring matrices bounded above and below by scalar multiples of the identity. The total loss in the violation including the trace correction is below $52/100000$. This is smaller than the proved gap.

Finally $pI_6/6+\Delta$ is separable. Write $\Delta=\tfrac12\sum_{j=0}^3\sigma_j\otimes X_j$ including $\sigma_0=I$. Each $X_j$ has operator norm at most $u=\|\Delta\|_1$ by trace duality. Every $uI_6+\sigma_j\otimes X_j$ is separable by diagonalizing the first factor. Half the sum uses $2u I_6$, covered by $pI_6/6$. Adding $(1-p)\rho_0$ preserves the common projective model by mixing, and applying the forward filter gives the required model for $\omega$. Thus the finite separation holds on the entire ball.
