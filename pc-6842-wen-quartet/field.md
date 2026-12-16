# Field localization and two oscillator estimates

Use [notation (1)](theorem.md). Here and throughout, spin factors are allowed in vector-valued oscillator functions.

## 1. Green bounds

For Euclidean layer distances in the box, **without wrapping**, we have
$$
 c/L\le G_{ij}\le C/(1+|i-j|),\qquad
 cL\le (G{\bf1})_i\le CL,\qquad
 \|G_{S,S}\|\le C\sqrt{|S|}                                          \tag{3}
$$
for every subset $S$ of the layer. In the last bound, order the distances in each row. At most $C(1+r)^2$ sites are within distance $r$. Thus the sum of the largest $k$ bounds is $O(\sqrt k)$, giving the assertion by symmetry. In particular $\|G\|\le CL$.

For completeness, integrate the Dirichlet heat kernel. In one dimension on $1,\ldots,M=3L$ the normalized sine modes have eigenvalues $4t\sin^2(\pi j/(2(M+1)))$. On central coordinates the first sine is uniformly bounded below before normalization. For times in $[K L^2,2K L^2]$, the ratio of the sum of the absolute higher-mode contributions to the first is at most $C\sum_{j\ge2}\exp(-cKt j^2)$, using $\sin y\ge 2y/\pi$ on $[0,\pi/2]$ and $4j^2-\pi^2\ge c j^2$ for $j\ge2$. Take fixed $K$ sufficiently large. The one-dimensional kernel is at least $c/L$ there. Multiplication of three kernels and integration gives the lower bound.

The killed kernel is dominated by the full-lattice kernel by the nonnegative adjacency expansion. For time $s\ge0$ the one-dimensional Fourier coefficients of $\exp[-2ts(1-\cos k)]$ are bounded by
$$
 C(1+s)^{-1/2}\min(1,(1+s)/j^2)
$$
at displacement $j$ (use the first alternative at zero). Use $1-\cos k\ge c k^2$ on $[-\pi,\pi]$ for the integral, and integrate by parts twice for the second bound. The differentiated integrand is bounded by $C(s+s^2 k^2)\exp(-c s k^2)$. Use the second alternative when helpful on a coordinate of maximal displacement. The integral of the product in dimension three is at most $C/(1+|i-j|)$. This proves (3).

## 2. Macroscopic wells

Put $m=2A G{\bf1}$, $E=E_1(H)$ and $E_{\rm cl}=-A^2{\bf1}^T G{\bf1}-JN$. An all-plus spin state with the displaced vacuum at $2Ah^{-1}R{\bf1}$ gives $E\le E_{\rm cl}$, since every $X_i$ changes checks. Let
$$
 D(u)=\min_{\sigma=\pm1}\|u-\sigma m\|_2 .
$$
For each fixed small $\rho>0$, if $\epsilon$ is sufficiently small in terms of $\rho$ and $L$ is large, the form of $H-E$ on functions supported on $D(u)\ge\rho L^2$ is at least $c_\rho L^3$ times their squared norm.

Indeed $h_1=RG^{-1}R^T\le h$, as $h^{-1/2}h_1h^{-1/2}$ is an orthogonal projection. Drop the nonnegative oscillator for $h-h_1$ and the kinetic energy in the remaining rank-$N$ oscillator. Since $\|h\|\le12t$ this gives
$$
 H\ \ge\ u^T G^{-1}u/4-(A+\epsilon)\|u\|_1-JN-CN .                \tag{4}
$$
The loss is order $N$ here. Keeping the remaining bath zero-point cancellation is important.

Take $b=A+\epsilon$, and $s_i=\operatorname{sign}(u_i)$ with either value at zero. Subtracting $E_{\rm cl}$ from the right of (4) yields at least
$$
 \frac{c}{L}\|u-2bGs\|_2^2
 +b^2({\bf1}^TG{\bf1}-s^TGs)-C\epsilon L^3-CN.
$$
If $r$ signs are in the minority, (3) makes the second term at least $cLr$. For a majority sign $\sigma$, $\|2bGs-\sigma m\|_2\le C L(\sqrt r+\epsilon L)$. Thus the two positive terms dominate $cD(u)^2/L-C\epsilon^2 L^3$. This proves the exterior bound. It does not distinguish the energies of the two wells.

Let $\psi$ be a normalized exact ground vector. For any real bounded Lipschitz coordinate cutoff $f$ with bounded gradient, the form identity is
$$
 \langle f\psi,(H-E)f\psi\rangle
   =\langle\psi,(\nabla f)^T h(\nabla f)\psi\rangle.                  \tag{5}
$$
This follows by testing the ground equation with $f^2\psi$. For any fixed $\delta>0$ small, make the exterior bound hold already from $D(u)\ge\delta L^2/4$. Use $f$ rising from zero to one between two successive fixed multiples of $L^2$ in the interval $[\delta L^2/4,\delta L^2/2]$. The probability beyond the upper threshold is at most $C L^{-7}$ times that beyond the lower. Using arbitrarily many fixed subdivisions gives
$$
       \|\mathbf1_{D(u)\ge\delta L^2/2}\psi\|^2=O(L^{-\infty}).       \tag{6}
$$
Only constants in the subdivision depend on the desired power. For one sign $\sigma$, a cutoff $g$ equal to one within $\delta L^2/2$ of $\sigma m$ and zero beyond $\delta L^2$ satisfies $\|g\psi\|^2\ge1/3$ and has right side in (5) of order $O(L^{-\infty})$. The neighborhoods are disjoint by (3). We will use this one well, whichever sign it has.

## 3. Estimates after any fixed displacement

Use coordinates $z$ relative to a new oscillator center and write $y=R^T z$, $B=B(z)$. In this section $a=\nabla_z+z/2$. Use the quadratic form abbreviation $B[f]=\langle f,B f\rangle$. Since $RR^T\le\|G\|h$ and $\|a_i^\dagger f\|^2=\|a_i f\|^2+\|f\|^2$ in site coordinates,
$$
           \sum_i\|y_i f\|^2\le CL B[f]+2N\|f\|^2 .                 \tag{7}
$$

Here is a sharper bound for rare, large deviations. Fix $\alpha>0$. On functions supported where $\|y\|_2\le2\delta L^2$,
$$
 \frac1L\sum_i\langle f,y_i^2\mathbf1_{|y_i|\ge\alpha L} f\rangle
        \le C_\alpha\delta\, B[f]+C_\alpha\delta^2 L\|f\|^2.          \tag{8}
$$
Take a smooth $0\le\chi\le1$ supported away from $(-\alpha/2,\alpha/2)$, equal to one at $|r|\ge\alpha$. Put $F_i=y_i\chi(y_i/L)$ and $D_f=\sum_i\langle f,y_i F_i f\rangle$. Pointwise on the support at most $C_\alpha\delta^2 L^2$ components of $F$ or their derivatives are active. By (3),
$$
 \langle Ff,G Ff\rangle \le C_\alpha\delta L D_f,
$$
where $Ff$ is the column of functions. In particular we may use the actual set of active coordinates at each point. Integrating by parts with the annihilation operators gives
$$
 D_f=2\operatorname{Re}\langle R Ff, a f\rangle+
       \sum_i\langle f,\partial_{y_i}F_i f\rangle
 \le 2(C_\alpha\delta L D_f B[f])^{1/2}
        +C_\alpha\delta^2 L^2\|f\|^2.
$$
The Cauchy inequality here uses $h^{-1}$ on the first factor and $h$ on the second. Absorb half of $D_f$ and divide by $L$ to get (8). The identity holds on the form domain by approximation since the $F_i$ have bounded derivative and at most linear growth. Only the subsequent pointwise bounds use the support restriction. This is where the loss proportional to the number of bad sites is kept small enough for the next energy scale.
