# Can a better choice of linear observations improve the exponents?

Here the budget $D$ counts real scalar linear functionals of the initial velocity in a realization. A design may use arbitrary linear combinations, with no restriction to Fourier coordinates. It receives their exact joint law, or may work with moments of that law. It does not observe the future. The class is the entire ball (1) of initial laws, without a homogeneity requirement. For clarity, these are **spatial information** costs. The number of moments, their precision and arithmetic work are separate resources.

Fix $B>0$ and $0<t_*\le T$ under (9). For all sufficiently large $D$ the minimax absolute error is

* of order $D^{-2}$ for expected energy in the fixed pair $\pm(2,1,0)$ at $t_*$, and for recovery of the entire expected energy spectrum at that time in sum norm,
* of order $D^{-1}$ for predicting the curve of time-integrated nonlinear transfer into all balls $|k_{\rm phys}|\le R$ through $t_*$ in supremum norm over $R$.

The constants are independent of $N,\kappa$. The second assertion requires one design to predict the whole curve. The corresponding rates also hold for the uniform two-point correlation in the spatial $L^1$ metric at $t_*$ and for the signed transfer vector integrated through $t_*$ in sum norm, respectively. For each of these problems, the lower bound holds even for fixed linear designs additionally given the entire initial two-position covariance tensor. It also holds for deterministic sequential designs receiving the joint laws of the selected coordinates as they proceed, **without** free prior knowledge of the full covariance. For the fixed energy problem Section 5 also allows sequential probes and the full covariance together. No assertion about randomized designs or arbitrary nonlinear observations is needed.

## 1. Upper bounds without logarithmic spatial loss

Let $P\ge1$ be a resolution parameter. For each $h$ put $s_h=P e^{-|h|/4}$. If $s_h<1$ omit this horizontal mode entirely. Otherwise use the vertical modes $|n|\le\lfloor s_h\rfloor$. The number of real coordinates, allowing real and imaginary parts in all three components, is at most
$$
 18P\sum_{h\in\mathbb Z^2}e^{-|h|/4}=C_0 P .
$$
Use $P=D/C_0$ for $D\ge C_0$. This schedule respects conjugacy. The heat evolution of omitted data has $Y$ norm at most $2B/P^2$. Indeed on retained horizontal modes the vertical tail gains the factor
$e^{-|h|/2}/(\lfloor s_h\rfloor+1)^2\le P^{-2}$ relative to (1), and on omitted horizontal modes use $T e^{-|h|/2}\le P^{-2}$. Sum against the initial weights in (1). Thus [the forecast proof](forecast.md) works with $\Theta=P^{-2}$ and $J=\max(1,\lceil2\log_2 P\rceil)$. Moments through $3J$ suffice. This yields both upper bounds.

## 2. Linear measurements with identical observations

Take the block $I=\{D+1,\ldots,5D\}$ of $4D$ positive vertical frequencies. If $A_\ell,B_\ell$ denote the two high wave profiles at frequency $\ell$ in either test below, impose on a real vector $c$ the $2D$ homogeneous conditions
$$
 \lambda_j\Big(\sum_{\ell\in I}c_\ell A_\ell\Big)
 =\lambda_j\Big(\sum_{\ell\in I}c_\ell B_\ell\Big)=0,\quad 1\le j\le D,
$$
for the chosen probes $\lambda_j$. The nullspace has dimension at least $2D$. Its orthogonal projector $\Pi$ has some diagonal entry at least $1/2$ by its trace. Take $c=\Pi e_{\ell_*}/\|\Pi e_{\ell_*}\|$ there. Then $\sum c_\ell^2=1$ and $c_{\ell_*}^2\ge1/2$.

Use independent uniform random signs $r,s$. Multiply the common low wave by $r$, the first high sum by $s$ and the second high sum by $\sigma rs$ for the two experiments $\sigma=\pm1$. All three signs are pairwise orthogonal as random variables, giving identical entire initial two-position covariance and zero means. Every measured observation equals that of the low wave alone for each realization. For a sequential deterministic procedure, first run it on the low-wave law. Impose the nullspace constraints on those selected probes. Induction shows that the entire observation history, including every joint law, is identical on the two actual inputs. This argument for sequential procedures does not give the algorithm the full covariance as side information before selecting probes.

## 3. Fixed energy pair

Use (15) of [sharpness.md](sharpness.md) with high profiles $A_\ell=e_2\cos(2x_1)\cos(\ell\zeta)$ and $B_\ell=e_1\cos(x_2)\cos(\ell\zeta)$ and low profile $e\sin(k\cdot x)$. Here the fields have zero initial vertical component. Use the three signs as above with the common factor $a$. Orthogonality in $\zeta$ gives exactly the same size bound (1) as for a single pair. The projection onto vertical index zero replaces $I_L(t_*)$ in (16) by
$$
 \sum_{\ell\in I}c_\ell^2 I_\ell(t_*)\ge
 \frac{1-e^{-2t_*}}{8(5D)^2}.
$$
The cross term with the low wave contains $r\cdot s\cdot(\sigma rs)=\sigma$. The reference tree estimate applies with $L=D+1$ as the smallest possible omitted harmonic. Although the new modes can now beat to nonzero small vertical frequencies, that estimate uses only the changed initial leaf. It bounds the full remainder by $O_{T,t_*}(a^4/D^2)$ without assuming any later gap in vertical support. A single sufficiently small $a>0$ proves the first lower bound. Integrating the two-point trace over the base position and taking a Fourier coefficient in the separation recovers the energy of the pair. This gives the stated correlation lower bound as well.

## 4. Transfer through a moving cutoff

Use (18) with low wave $W=a r\sin x$, and transverse waves $a s c_\ell\cos(\ell\zeta)$ and $a\sigma rs c_\ell\cos(x+\ell\zeta)$. Thus $A_\ell$ and $B_\ell$ are the two unit-amplitude transverse waves and $W$ is rescaled as in (1). They have uniform size in (1). The transverse equations at distinct $\ell$ decouple exactly because there is no $x_2$ dependence. In the notation of (18), for each $\ell$ remove the factor $s c_\ell$ from the solution and use drift sign $r$ and relative initial sign $\sigma r$. Their product is $\sigma$.

Take $R=N\ell_*$. All frequencies above $\ell_*$ are excluded. At $\ell_*$ exactly the horizontal zero pair is included, contributing $c_{\ell_*}^2$ times (19) with $L=\ell_*$. For $\ell<\ell_*$ the cutoff includes both initially active horizontal indices 0 and 1 of the complex profile, with their physical conjugates. In the free heat evolution their total nonlinear transfer tested on that cutoff is zero. Indeed the horizontal projection is the identity on that two-mode input and multiplication by $-ir\ell a e^{-\nu t}\sin x$ is skew.

To bound the error of this cancellation, let $P_R^\ell$ be the horizontal Fourier projection onto the included indices and $D_\ell$ the skew multiplication just described. In the complex profile pairing for the transfer, replace $g$ by its free heat evolution $g^0$. The absolute difference before the common factor $c_\ell^2 e^{-2\kappa\ell^2t}/2$ is at most
$$
 \left|\operatorname{Re}\langle P_R^\ell g,D_\ell g\rangle
 -\operatorname{Re}\langle P_R^\ell g^0,D_\ell g^0\rangle\right|
 \le(\|g\|_2+\|g^0\|_2)\ell a\|g-g^0\|_2\le4\ell^2a^4t .
$$
After integration and summation the total remainder is $O(a^4/(D+1)^2)$. The main term at $\ell_*$ has opposite signs and size at least a fixed multiple of $a^3/D$ for all sufficiently large $D$. This gives the second lower bound. The sum norm of integrated modal transfer controls the supremum over ball sums.

The two tests use the same information argument with different initial data. Optimal rates concern the stated worst-case errors. There is no claim that every physical flow has comparable error.

## 5. Sequential probes even with a covariance oracle for fixed energy

There is a stronger result for the first rate. Announce the whole initial covariance even before the algorithm chooses its probes. Let $d=4D$ and run the deterministic procedure on a reference law with low sign $r$ and high amplitudes $c,v$ on $A_\ell,B_\ell$ of Section 3. Here $r$ is a fair sign, and $c,v$ are independent random coordinate vectors in $\mathbb R^d$, each uniform on the $2d$ signed unit coordinate vectors, independent also of $r$. Scale all waves by $a$ as before. In particular both coefficient covariances are $I_d/d$.

From the resulting $D$ probes form the orthogonal projector $P_0$ onto the common kernel of their restrictions to the **second** high family $B_\ell$. Its rank is at least $3D$. Take $Q_0=I_d-P_0$. In the two comparison laws keep $r,c$ and replace $v$ by
$$
 w_\sigma=Q_0 v+\sigma r P_0 c .
$$
Then $\|w_\sigma\|\le\sqrt2$. The bound (1) still holds with $K=1000$ before multiplication by $a$. Independence and $P_0Q_0=0$ imply
$$
 \mathbb E[w_\sigma w_\sigma^\top]=I_d/d,\qquad
 \mathbb E[c w_\sigma^\top]=0,\qquad
 \mathbb E[r w_\sigma]=0 .
$$
The mean and covariance of the full **field** equal the announced ones, including all off-diagonal entries. Moreover $w_\sigma-v$ lies in the kernel for each realized sample. Every selected linear observation agrees exactly with its reference value, so even a procedure using the joint law at each step and the prior covariance selects the same probes by induction.

The leading signed term in the expected energy (16) now uses
$$
 \sum_\ell I_\ell(t_*)\,\mathbb E[r c_\ell (w_\sigma)_\ell]
 =\frac{\sigma}{d}\sum_\ell I_\ell(t_*) (P_0)_{\ell\ell}.
$$
Its magnitude is at least $(3/4)\min_{\ell\in I} I_\ell(t_*)$. Section 3 controls the remainder pathwise as before. Thus the fixed-energy rate cannot be improved in this stronger model either. This extension does not assert the moving-cutoff lower bound when both forms of extra information are combined.
