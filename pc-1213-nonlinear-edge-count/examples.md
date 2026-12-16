# Strong coupling, multiple modes and escape

## A pump with extra pairs of crossings

On the right half-line take two orbitals $a_n,b_n$ per cell. Let $t$ run from $0$ to $2\pi$, increasing smoothly with all positive-order derivatives vanishing at $0,\pi,2\pi$ and derivative positive in both open halves. This just smooths the switches as a function of the setting. Use the dimer matrix
$$
             A(t)=\begin{pmatrix}\cos t&\sin t\\ \sin t&-\cos t\end{pmatrix}.
$$
Use ordered dimers $(a_n,b_n)$ on the first half and $(a_{n+1},b_n)$ on the second half. The full-line laws match at the switches. In each dimer let $P_\pm=(I\pm A)/2$ and take
$$
 F_n(z)=A z+\lambda_n\sin^4 t
       \big(\|P_+z\|^2P_+z-\|P_-z\|^2P_-z\big)
$$
with any bounded nonnegative, possibly aperiodic sequence $\lambda_n$. This conserves power. Since $A^2=I$, every limiting bulk obeys $\operatorname{Re}\langle Az,F(z)\rangle\ge\|z\|^2$ for all powers, even with arbitrarily large coefficients. One may also multiply the **linear and nonlinear** dimer law by a positive bounded disordered weight $w_n(t)=1+d_n\sin^4 t$ with $0\le d_n\le1$. This preserves the gap and positivity, and interpolates back to $1$. Thus even the linear limit need have no translation symmetry.

The unpaired $a_0$ in the second half has the scalar equation
$$
              F_0^{\rm end}(a_0)=\cos t\,(1-\lambda\sin^4 t\,|a_0|^2)a_0
$$
for a boundary constant $\lambda\ge0$. All laws match to all orders at the switches. The linear edge eigenvalue $\cos t$ crosses zero upward at $3\pi/2$, so $J=+1$. Every full dimer vanishes in a stationary solution by positivity. At power $p$ the end gives one root when $\lambda p<1$, a cubic zero when $\lambda p=1$, and three distinct roots with signs $+,-,+$ when $\lambda p>1$. The signs follow by differentiation since the horizontal complement consists of invertible complex dimer blocks. In particular following just the central crossing at high power gives **the wrong sign**. At the degenerate power the degree still forces existence. Perturbing the end or finitely many dimers within the class need not preserve the three individual modes.

## Static example with coexistence at fixed power

Use $m$ copies of $(Da)_n=w_n a_{n+1}$, $1\le w_n\le2$, on a half-chain. Weights may be aperiodic and different in each copy. The whole-line block is invertible and the half-chain index is $m$. In each copy set
$$
       G_n(a)=w_n a_{n+1}(1+\lambda_n |a_{n+1}|^2),\qquad
       \lambda_n\ge0\quad(n\ge1),\qquad \lambda_0=-\beta<0 .
$$
Use bounded coefficients. Extend the map conservatively by taking the two Wirtinger derivatives with respect to $\bar a,\bar b$ of the real Hamiltonian $2\operatorname{Re}\sum_n \bar b_n G_n(a)$, summed over the copies. The series and gradient exist by Cauchy–Schwarz and the local polynomial estimates. Phase invariance gives (1) and on $b=0$ the field is $(0,G(a))$. The limiting equations on that sublattice have only zero, for every amplitude.

Already in one copy $a_0$ alone is allowed at every power. Also $|a_1|^2=1/\beta$ with $|a_0|^2=p-1/\beta$ and other entries zero is allowed at $p\ge1/\beta$. At strict inequality an entire relative phase circle coexists with the single-cell mode. They all have the same setting, power and carrier. The theorem survives any finite-core coupling of the copies preserving the stated restrictions, including arbitrarily strong ones. It guarantees at least $m$ orthogonal rays even when this explicit construction ceases to work. Coexistence concerns exact stationary solutions. No stability or input-output hysteresis test has been performed.

## Why the bulk condition has content

Change $\lambda_n$ to $-\beta$ everywhere in the static example. This leaves the linear index and the linear gap unchanged. At power $1/\beta$ each unit site vector on the first sublattice gives a normalized zero. Moving the site to infinity gives no norm-convergent subsequence and no uniform exponential localization about the interface. A translated whole-line solution is exactly what the exclusion detects. This example refutes a compactness inference from the linear gap alone. It does not refute existence in every model after the exclusion has failed.

## Comparison

* [Wong, Loring and Cerjan](https://arxiv.org/abs/2307.08374) develop local markers and protection bounds for self-consistent states. Here the bulk exclusion and real-space index can force existence before finding any edge state.
* [Sone et al.](https://arxiv.org/abs/2307.16827) study nonlinear Chern numbers and the weak-nonlinearity correspondence. [Jézéquel and Delplace](https://arxiv.org/abs/2107.10016) study continuation of nonlinear edge modes. [Liu Bi Tao, Roy and Gong](https://arxiv.org/abs/2610.04984) investigate real-space nonlinear chiral transitions and localization. We count the whole normalized solution set, including singular parameter values, within a component protected by a nonlinear exclusion on all escaping limits. No comparison of the nonlinear derivative to a gap, simple branch assumption or periodic-cell ansatz is used.
* [Zhou](https://arxiv.org/abs/2403.12480) treats nonlinear symmetry and static modes even without requiring phase symmetry. [Guo et al.](https://arxiv.org/abs/2403.10590) study continued chiral protection and its implementation. [Sone et al.](https://arxiv.org/abs/2403.03038) analyze breakdown through spatial chaos. We assume global phase equivariance, impose a bulk condition against escape, and obtain orthogonality at prescribed power by adding successive constraints. These differences in hypotheses matter for comparisons.
* The linear ingredients belong to established pump and chiral index theory, for example [Esslinger, Graf and Santi](https://arxiv.org/abs/2408.14579) and [Graf and Shapiro](https://arxiv.org/abs/1801.09487). Our proposal is the nonlinear extension under the stated compactness test, including a connected spanning set and the constrained multiplicity argument. We require an actual linear gap. We do not extend results on mobility gaps here.
* Return to [bulk.md](bulk.md) and [modes.md](modes.md) for the proofs. Loss, arbitrary higher-dimensional structures, phases created beyond the exclusion threshold and long-time stability remain outside the result.
