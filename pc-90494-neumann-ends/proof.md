# A global Neumann inequality for hexahedra with parallel parallelogram ends

Denis Titov · Independent researcher · PC-90494

## 1. Result and geometric scope

Write $\mu_1$ for the first positive Neumann eigenvalue. The question in [PC-90494](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90494) asks for the sharp global maximum over all convex polytopes of cube type at fixed volume. [Osting and Viator, Theorem 1.1(c) and Remark 1.4](https://arxiv.org/abs/2610.30463) give local maximality in general dimension.

**Theorem.** In dimension three suppose one pair of opposite faces consists of parallelograms in parallel planes. Then
$$
 |\Omega|^{2/3}\mu_1(\Omega)\le\pi^2
$$
with equality exactly for a cube. The two parallelograms may have different aspect ratios and their centers need not be vertically aligned. The result allows arbitrary nonsingular affine distortion. In dimension $d>3$ the corresponding normalized bound $|\Omega|^{2/d}\mu_1\le\pi^2$ with the same rigidity holds for every nonsingular affine image of the product of such a solid with $d-3$ intervals.

The three-dimensional result includes both expansion in two directions and expansion in one direction coupled to contraction in the other. There is no smallness assumption on the taper or the distortion. We leave general cubical polytopes open.

Corresponding edges of the two ends are parallel, because each lateral face meets the two parallel planes in parallel lines. Convexity and the face incidences give the same cyclic ordering of these edge directions. Sections between the ends interpolate the vertices linearly along the four joining edges. After a translation the solid is $L\Omega_0$, with $L$ invertible and
$$
 \Omega_0=\{(X(z)r,Y(z)p,z): |r|,|p|,|z|<1/2\},
 \qquad X=1+sz,\quad Y=1+tz,\quad |s|,|t|<2 .
$$
Indeed take the columns of $L$ to be the two directed middle-section edges and the displacement between end centers. We normalize volume to one throughout the proof in three dimensions. Put
$$
 D=1+st/12,\qquad M=L^{-1}L^{-T},\qquad \det M=D^2 .
$$
Here $D=\int XY\,dz$ is the volume of $\Omega_0$. Let $\mathbb E$ denote normalized integration there, so $r,p$ are independent uniforms also independent of $z$, whose density is $XY/D$. Gradients below are in the Cartesian reference coordinates $(Xr,Yp,z)$.

Suppose $\mu_1\ge\pi^2$. Then for all real tests
$$
 \mathbb E(\nabla f)^T M \nabla f-\pi^2 {\rm Var}(f)\ge0, \tag{1}
$$
where the expectation in the first term acts on the entire quadratic form. We will show that $s=t=0$ and $M=I$.

## 2. Two families of tests

Let $q=1/\pi^2$, $c=1/12-q/2$ and put
$$
 \begin{aligned}
 U_s&=1+(s^2+st)/4+s^3t/80,\qquad m_s=U_s/D=\mathbb E X^2,\\
 B&=D-stq/2,\qquad A=D(D+stq/2)-8q^2(s+t)^2,\\
 R&=(1/12+st/80)D-(s+t)^2/144,\\
 Z&=A/(DB),\qquad Z_0=R/(qD^2).
 \end{aligned}
$$
Subscript $t$ on a transverse quantity exchanges $s,t$. Testing linear functions gives
$$
 M\succeq \operatorname{diag}(\pi^2 m_s/12,\pi^2 m_t/12,Z_0), \tag{2}
$$
since the covariance is diagonal and $Z_0=\pi^2{\rm Var}(z)$. Also
$$
 Z=\frac{{\rm Var}(\sin(\pi z))}{\mathbb E\cos^2(\pi z)}.
$$
Indeed $\mathbb E \sin(\pi z)=2q(s+t)/D$, $\mathbb E\cos^2(\pi z)=B/(2D)$ and $\mathbb E\cos(\pi z)=2[1+st(1/4-2q)]/(\pi D)$.

Now test all combinations of
$$
 X\sin(\pi r),\qquad Y\sin(\pi p),\qquad \sin(\pi z).
$$
The variations in the first two amplitudes control the axial derivatives even in a strong taper. For instance the first gradient equals
$$
 (\pi\cos(\pi r),0,s[\sin(\pi r)-\pi r\cos(\pi r)]) .
$$
The bracket is odd, with mean square $(\pi^2/12-1/2)/2$. Subtract the means and divide the functions by $\pi/\sqrt2,\pi/\sqrt2,\pi\sqrt{\mathbb E\cos^2(\pi z)}$, respectively. Independence and parity make the mass terms diagonal. The matrix of (1) must be positive semidefinite. Its diagonal is
$$
 M_{11}-m_s+cs^2 M_{33},\quad
 M_{22}-m_t+ct^2 M_{33},\quad M_{33}-Z \tag{3}
$$
and its off-diagonal entries are $k_{ij}M_{ij}$ with
$$
 k_{12}=8q,\qquad
 k_{13}=k_{23}=\frac{2\sqrt2}{\pi}
 \frac{\mathbb E\cos(\pi z)}{\sqrt{\mathbb E\cos^2(\pi z)}} .
$$
This step retains the interactions of the three tests under shear.

## 3. Scalar bounds, certified on a compact square

Define $P_s=m_s-cs^2 Z$, $P_t=m_t-ct^2 Z$. The required bounds are
$$
 \begin{gathered}
 Z>0,\quad Z_0\ge 3Z/4,\quad k_{ij}\ge7/10,\quad
 P_s>0,\quad P_t>0,\quad cs^2 Z\le P_s/10,\quad ct^2 Z\le P_t/10,\\
 P_s P_t Z\ge D^2,\quad \text{strict if }s^2+t^2>0.               \tag{4}
 \end{gathered}
$$
Here is a finite rational proof, including an algorithm to reproduce every coefficient. Since $D,B>0$, put $L_s=U_s B-cs^2 A$, $L_t=U_t B-ct^2 A$. We verify strict positivity for
$$
 A,\quad 4RB-3qAD,\quad
 6400q^2[1+st(1/4-2q)]^2-49DB,\quad
 L_s-10cs^2 A,\quad L_t-10ct^2 A
$$
and nonnegativity for
$$
 A L_s L_t-D^5B^3-(s^2+t^2)/1000 .                    \tag{5}
$$
These imply (4) since $P_s=L_s/(DB)$, the cosine average is positive, and $8q>7/10$.

In [check.py](check.py) use simultaneous sign reversal and exchange of the slopes to set $s=2x$, $t=\pm2xy$. Take $q=(10132+u)/100000$ with $x,y,u\in[0,1]$. The enclosure for $q$ follows by alternating sums in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$. For a power coefficient of degree $i$ in a variable with total degree $d$ in that variable, distribute it to Bernstein coefficients $j\ge i$ with weights $\binom{j}{i}/\binom{d}{i}$. This identity follows from the binomial theorem. Do it in all three variables. Since the product basis is nonnegative and sums to one, the following exact counts per sign suffice.

| Polynomial in order above | Degrees | Coefficients | Zero | Negative |
|---|---|---:|---:|---:|
| First | 4,2,2 | 45 | 0 | 0 |
| Second | 6,3,3 | 112 | 0 | 0 |
| Third | 4,2,4 | 75 | 0 | 0 |
| Fourth | 6,2,3 | 84 | 0 | 0 |
| Fifth | 6,4,3 | 140 | 0 | 0 |
| (5) | 16,8,8 | 1377 | 162 | 0 |

In particular (5) keeps a strict quadratic margin all the way to the origin. There is no inference from a floating point grid.

## 4. Excluding distortion

Normalize by $S=\operatorname{diag}(P_s,P_t,Z)$ and set $N=S^{-1/2}MS^{-1/2}$. Then $\det N\le1$ by (4) and $N\succeq(3/4)I$ by (2). Congruence by the same diagonal matrix in (3) gives a positive semidefinite test matrix with off-diagonal entries $k_{ij}N_{ij}$ and diagonal
$$
 \delta_1=N_{11}-1+b_s(N_{33}-1),\qquad
 \delta_2=N_{22}-1+b_t(N_{33}-1),\qquad
 \delta_3=N_{33}-1,
$$
where $b_s=cs^2 Z/P_s$, $b_t=ct^2 Z/P_t$, both in $[0,1/10]$.

Let $T=\operatorname{tr}N-3$ and $\Delta=\delta_1+\delta_2+\delta_3$. All $\delta_i\ge0$. Both transverse correction terms must be kept when comparing the traces. In fact
$$
 T=\Delta-(b_s+b_t)\delta_3
 \ \ge\ (1-b_s-b_t)\Delta\ \ge\ \tfrac45\Delta .
$$
Thus $0\le\delta_3\le\Delta\le 5T/4$.
Also $T\le 2(3/4)+(3/4)^{-2}-3=5/18$. Indeed the logarithms of the three eigenvalues are bounded below by $\log(3/4)$ with sum at most zero. The sum of exponentials is maximized at a vertex of this simplex.

The two by two minors give $N_{ij}^2\le\delta_i\delta_j/.49$ for $i\ne j$. Bounding each diagonal square $(\delta_i-b_i\delta_3)^2$ above by $\delta_i^2+b_i^2\delta_3^2$ for $i=1,2$ gives
$$
 \operatorname{tr}((N-I)^2)
 \le \tfrac{100}{49}\Delta^2+\tfrac1{50}\delta_3^2
 \le \left(\tfrac{100}{49}+\tfrac1{50}\right)\tfrac{25}{16}T^2
 =\tfrac{5049}{1568}T^2\le\tfrac{13}{4}T^2 .
$$
For $x\ge3/4$, $\log x\ge x-1-\tfrac23(x-1)^2$, by differentiating the difference on each side of one. Thus
$$
 0\ge\log\det N\ge
 T-\tfrac{13}{6}T^2 \ge \tfrac{43}{108}T .
$$
The right side is positive for $0<T\le5/18$. Hence $T=0$, $N=I$. This forces equality in the product bound of (4), so $s=t=0$, $S=I$, $M=I$. At unit volume this is precisely a cube. Separation of variables gives equality there.

## 5. Extension by an oblique segment

Suppose a base in a hyperplane is extruded along a segment of length $l$ in a transverse unit direction $e$. Project the base orthogonally onto $e^\perp$ to get $B$. The fibers have length $l$ and the volume is $l|B|$. Lifting tests on $B$ and testing $\sin(\pi e\cdot x/l+\phi)$ yield
$$
 \mu_1(\Omega)\le\min\{\mu_1(B),\pi^2/l^2\}.
$$
Choose the phase to make the sine mean zero. Its squared sine and cosine have equal integrals on each fiber. If the normalized inequality holds in dimension $d-1$ on $B$, taking the weighted geometric mean with exponents $(d-1)/d$ and $1/d$ proves it in dimension $d$.

At equality both bounds must be attained, $l=|B|^{1/(d-1)}$ and $B$ must be a cube if the base theorem has rigidity. The sine then attains the variational minimum. Its normal derivative vanishes on the relative interior of each end facet by the weak eigenfunction equation and local integration by parts. Since the normal has nonzero component along $e$, the cosine vanishes on that facet, forcing $e\cdot x$ constant there. The ends are perpendicular to $e$ and the solid is a cube.

The projection is an affine isomorphism of the original base hyperplane onto $e^\perp$. Iteration therefore proves the asserted extension for affine images of products. Separately, using [Endo and Osting, Theorem 1.1](https://arxiv.org/abs/2609.02784) as input, the same argument applies to arbitrary convex quadrilaterals extruded successively in transverse directions. This planar input is unnecessary for the theorem in §1.
