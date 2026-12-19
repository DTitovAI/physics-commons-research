# Two applications of the criterion

## A. An affine law, with no restrictions on stagnation or multiplicity

Suppose $\Delta\psi=a\psi+c$ on any smooth connected bounded planar vessel, with $\psi$ constant on each boundary component. Then $\omega=\Delta\psi$ is accumulated in $C^1$ modulo the equivalences of PC-10037. No Morse condition is needed here.

If $\omega=0$, small multiples of a nonzero first Dirichlet eigenfunction give profiles inequivalent to zero. To obtain infinitely many distinct classes tending to zero take scaled eigenfunctions of distinct eigenvalues. The eigenvalue is invariant under both equivalences.

Let $\omega\ne0$, so $\psi$ is nonconstant. Put $K=\ker_D(\Delta-a)$. If $K=0$, perturb the equation by adding $\sum_{j=1}^3 t_j\psi_{\rm new}^{j+1}$ on the right, keeping the wall values. The implicit function theorem in $C^{2,\alpha}$ with zero-trace variations gives a smooth family. Its three vorticity derivatives are independent by injectivity of the Dirichlet Laplacian and independence of these powers on an interval. The projection argument in Section 5 of [the proof](proof.md) applies.

If $K\ne0$ then $a<0$. Adding $v\in K$ to $\psi$ adds $av$ to $\omega$ and keeps the affine equation. The $L^2$ projection onto $K$ commutes with vessel isometries, since they preserve the Dirichlet Laplacian. If $\omega\notin K$, vary the ratio of the norm of this projection to the norm of the orthogonal component by arbitrary small such additions. This gives distinct classes.

It remains to consider $0\ne\omega\in K$. Shift the stream function by the constant $c/a$, so $\psi=\omega/a$ has zero trace and $\Delta\psi=a\psi$. The unit sphere of $K$ near the normalized profile gives infinitely many inequivalent directions if $\dim K\ge3$, since the isometry orbits have dimension at most one and each is compact. The same holds for dimension two if the isometry image is finite. Allowing an overall sign changes none of these arguments.

For dimension one, or for dimension two with infinite image, there is a finite symmetry subgroup $H$ fixing $\psi$ with $K^H=\mathbb R\psi$. In dimension one use the trivial subgroup. In dimension two an infinite closed symmetry group of a bounded planar domain contains all rotations about its centroid, hence the domain also has reflections. The rotation representation on $K$ must be nontrivial, hence covers the circle of rotations of this two-plane. A physical reflection acts on $K$ by an orthogonal transformation conjugating these rotations to their inverses, so is a reflection. Compose it with a rotation to fix precisely the line through $\psi$.

In that invariant space solve
$$
\Delta w=(a+b)w+\sum_{j=1}^3 t_j w^{j+1},\qquad
w|_{\partial\Omega}=0,\qquad \int_\Omega(w-\psi)\psi=0.
$$
The linearization in $(w,b)$ at $(\psi,0)$ and $t=0$ is an isomorphism by the simple-kernel Fredholm alternative, since the $b$ column is $-\psi$. The derivatives of the new vorticity in the three free parameters are independent. A zero combination would give a harmonic variation with zero trace and then a vanishing linear combination of $\psi,\psi^2,\psi^3,\psi^4$. This is impossible for a nonzero parameter direction. The same quotient argument finishes the proof. All these semilinear equations give steady Euler fields by the pressure calculation of Section 5.

## B. A noncircular resonant family with singular slope

We construct examples where both the smoothing and the finite-dimensional controls have a role. Fix an ellipse with distinct axes sufficiently close to the unit circle, centered at zero. Let $\lambda>0$ be the first Dirichlet eigenvalue and $\phi>0$ its eigenfunction normalized by $\phi(0)=1$. It is even in both coordinates, has only one critical point, a nondegenerate maximum at zero, and has nonvanishing wall gradient. To see the last assertions start with the unit disk. Simplicity gives a radial first eigenfunction, $(r\phi')'=-\lambda r\phi<0$ for $0<r<1$, and its central Hessian is $-\lambda I/2$. Pull nearby ellipses linearly to the disk. The simple eigenpair continues in $C^{2,\alpha}$ by the implicit function theorem with point normalization (the eigenvalue column pairs nontrivially with $\phi$). Positivity persists by strict boundary derivative and interior compactness. Negative definite Hessian near zero and gradient separation elsewhere persist. The two symmetries keep the maximum fixed.

Take $\beta=3/4$ and seek
$$
\begin{aligned}
0&=\Delta u+(\lambda+a)u+c+\epsilon(1-u)^\beta,\\
0&=\Delta v+(\lambda+a)v-\epsilon\beta(1-u)^{\beta-1}v.
\end{aligned}
$$
Both unknown functions have zero trace, are even in both coordinates, and satisfy $u(0)=v(0)=1$. Work with $u$ in $C^{2,1/2}$ and $v$ in $W^{2,3}$, with targets $C^{0,1/2}$ and $L^3$ respectively. At $\epsilon=0$ use $(u,v,a,c)=(\phi,\phi,0,0)$.

Here is a justification of the implicit function step at the singularity. In this affine slice $1-u$ is comparable to $|x|^2$ near zero, uniformly, and is bounded below away from that neighborhood. Variations $h$ obey $|h|\le C\|h\||x|^2$, $|\nabla h|\le C\|h\||x|$. Thus the first power map and its first two directional derivatives in $u$ are $O(|x|^{2\beta})$ with gradients $O(|x|^{2\beta-1})$ for unit directions. These give uniform Lipschitz bounds, sufficient for differentiability into $C^{0,1/2}$ by Taylor's formula. The negative power and its first two variations are bounded by $C|x|^{-1/2}$, in $L^3$ in two dimensions. Multiplication by $v$ is bounded there by Sobolev embedding. The second equation is understood almost everywhere. These estimates give continuously differentiable maps on the indicated neighborhood.

Linearizing at zero parameter, the two rows on variations $(h,k,A,C)$ are
$$
(\Delta+\lambda)h+A\phi+C,\qquad
(\Delta+\lambda)k+A\phi .
$$
Pair the second with $\phi$ to determine $A$ and the first to determine $C$, using $\int\phi>0$. The two Dirichlet problems then have unique solutions with zero central variations by simplicity and elliptic estimates. The inverse is bounded, also in the even subspaces.

For every sufficiently small nonzero $\epsilon$ this constructs a Morse stream $u$ with $\omega=\Delta u\in C^1$, because $(1-u)^\beta$ has gradient vanishing at zero. Its law
$F(s)=-(\lambda+a)s-c-\epsilon(1-s)^\beta$ has unbounded derivative at the maximum. The linearized operator $\Delta-F'(u)$ has a positive Dirichlet kernel vector $v$, positive by $C^1$ closeness and the boundary derivative. The full kernel is simple. Indeed from $E$ to $L^p$ for $1<p<2$ the operators approach $\Delta+\lambda$ in norm by the uniform $L^3$ estimate and the $C^0$ embedding. The unperturbed operator is bounded below on a codimension-one complement. Small perturbations have kernel dimension at most one, without a symmetry restriction. The positive mode is detected by any regular circle. Thus the main theorem applies with a genuinely singular slope and a noninvertible linearization in a noncircular vessel.
