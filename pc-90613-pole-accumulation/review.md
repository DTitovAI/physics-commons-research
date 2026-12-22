# Internal review · PC-90613

## Independent count at fixed degree

The question only needs one angular degree. Here is a second way to count the radial roots, using a free boundary Green function on a contour instead of an asymptotic expansion of the determinant.

Keep $z$ on a circle of fixed radius $r_0$ about $X_n$, with $0<r_0<\min(1,\pi/(3L))$. Multiply both $\Lambda a+V$ and $\beta_\ell$ by a real homotopy parameter $\tau\in[0,1]$. The boundary determinant is continuous in $\tau$ and holomorphic in $z$. On the circle $|\cos zL|$ has a positive lower bound independent of $n$ by periodicity. A homogeneous solution with zero left value and right derivative $\tau\beta_\ell y(L)$ would satisfy

$$
 y(s)=\frac{\tau\beta_\ell y(L)\sin(zs)}{z\cos(zL)}
 -\tau \int_0^L
 \frac{\sin(z\min(s,u))\cos(z(L-\max(s,u)))}{z\cos(zL)}
 (\Lambda a(u)+V(u,k))y(u)\,du.
$$

This follows by taking the free inverse of $-\partial_s^2-z^2$ with zero left value and zero right derivative, then adding the solution with the indicated right derivative. The derivative jump of the kernel is $-1$. The right side is bounded by $C_\ell\|y\|_\infty/n$ independently of $\tau$. Hence there are no zeros on the circle for large $n$. The argument principle preserves the number of zeros of the normalized initial-value determinant, which at $\tau=0$ is one. Taking $\ell=0$ alone recovers accumulation. The finer locations and count across angular degrees use the proof.

## Attempts to break the argument

* **Spurious division at the ball boundary.** The imaginary part of $k^2$ excludes a real Dirichlet eigenvalue even if the real part of $k^2$ is small. Compactness for finitely many degrees and the explicit series for large degrees give the required simultaneous control.
* **Coordinate singularity.** The inner radius stays positive. At the ball center the angular factor times $r^\ell$ is a harmonic polynomial. The original radial solution in the shell satisfies both matching conditions. The fields are nonzero and lie in the stated weak spaces.
* **Duplicate roots.** The inverse branch can identify opposite values of $z$. All disks used have positive real part. Within one angular window the center separation is of order at least $n^{-1/2}$ and the error radius is of order $n^{-1}$. The count uses just one spherical harmonic per degree.
* **Growing angular barrier.** An estimate obtained by treating the entire centrifugal term as a bounded perturbation would lose the angular count. The variable phase retains its first-order contribution in the bulk and the order-$\ell$ contribution from the ball at the boundary. The derivative residual is controlled in the proof before applying the boundary functional.
* **Direct numerical test.** [check.py](check.py) uses the quadratic formula for the pole branch and a fourth-order integrator for the original equation in $r$. It starts with $W(\varepsilon)=0$ and $W'(\varepsilon)=\varepsilon^{-p}J(\varepsilon)^{1/4}$ and recomputes the matching error at double resolution. The 18 tests include the parameters used for the two-dimensional illustration in the paper and a three-dimensional case near the allowed threshold. These are floating-point diagnostics. No conclusion requires a numerical zero.

## Literature and scope

The starting point is [Cakoni, Hovsepyan and Vogelius](https://arxiv.org/abs/2304.09461), especially Theorem 3.1, Conjecture 3.2 and Section 4. They already use a mode determinant for their numerical study. The contribution here is analytic control at the singular endpoint, including a distinct-frequency count. [Engström and Torshage](https://arxiv.org/abs/1709.01462) address accumulation for analytic operator functions including rational pencils. We do not assume their sufficient conditions hold for this pair of coupled boundary problems. [Hovsepyan](https://arxiv.org/abs/2304.09470) studies a Born approximation. [Cakoni, Hovsepyan, Lassas and Vogelius](https://arxiv.org/abs/2401.00998) discuss a different nonlinear problem. None is used as an accumulation theorem here.

A search on the model, author names, pole accumulation and transmission eigenvalues, and a comparison with public proposal and solution texts found no earlier proof of this particular claim. This is an internal comparison with a limited search. Priority and the proof still require external review. No assertion about real-frequency invisibility follows.
