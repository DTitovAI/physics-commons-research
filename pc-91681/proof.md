# Pauli outcomes and Wigner negativity multiplicity on two qudits

Denis Titov · [Physics Commons PC-91681](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91681) · partial result

## 1. Claims and conventions

Let $d$ be an odd prime. Use the Weyl operators, symplectic form, normalized Wigner function $W$, Pauli stabilizer space $S$ (all eigenphases allowed) and negativity multiplicity $m$ in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17949). We address the question of [Ramya and Prakash, §7 and p. 33](https://arxiv.org/abs/2612.42029).

**Theorem 1.** For a pure state, $m=2-\dim S$ if **any** nonidentity Pauli has an outcome of probability at least
$$
 1-\varepsilon_d,\qquad \varepsilon_d=\min\{1/500,1/(3d)\}.
$$
There is also a separate criterion. A squared overlap strictly greater than $1-1/(2d)$ with any two-qudit stabilizer state suffices.

**Theorem 2.** For Haar probability on pure states, except on a set of probability at most $\min\{1,B_d\}$, **every** symplectic plane $K$ has a coset of $K^\perp$ with sum at most $-1/(20d^2)$, hence $m=2$ and $S=0$. With $\Phi$ the standard normal cdf, one may use
$$
\begin{aligned}
 B_d={}&e^{-(1-\log 2)d^2}+d^2(d^2+1)\left[
 e^{-(1/4-\log(5/4))d}
 +\tfrac{d-1}2 e^{-(\log 2-1/2)d}\right.\\
 &\left.\hspace{32mm}+e^{-d/50}
 +\Phi(27\sqrt2/20+1/5)^d\right].
\end{aligned}
$$
Thus the exceptional probability is exponentially small as $d$ grows. The explicit bound can be vacuous for small $d$.

**Theorem 3 (§6).** For $d=3$ the equality holds if some nonidentity Pauli has any outcome of probability zero. The universal pure-state question remains open.

A plane means a nondegenerate two-dimensional symplectic subspace unless otherwise specified. Orthogonal plane pairs are the conjugates of the two local phase spaces under symplectic maps, implemented by Cliffords. Coset sums for a plane are exactly the one-qudit Wigner function of the corresponding reduction, up to relabelling. Indeed summing the Fourier formula in the question over $K^\perp$ retains just the modes in $K$. We use standard odd-prime Clifford covariance and the finite Hudson theorem of [Gross](https://arxiv.org/abs/quant-ph/0602001). Equivalently, the basis-change assertion follows because $T_v\mapsto T_{Mv}$ for symplectic $M$ preserves the Weyl product and adjoint on a basis of the full matrix algebra and is implemented by a unitary.

An isotropic subspace gives a genuine joint measurement and cannot be negative. Two orthogonal negative subspaces must therefore be complementary planes, since their dimensions are at least two and sum to at most four. In particular $m\le2$. If $\dim S=2$ the state is a stabilizer state with $m=0$. If $\dim S=1$ the full Wigner function has a negative value by Hudson, so $m\ge1$. In any split, a stabilizing Pauli acts either on one factor (that reduction is a Pauli eigenstate) or on both (both reductions commute with a nonidentity Pauli in their respective factors). A one-qudit nonidentity Pauli has simple spectrum, so in the latter case both reductions are mixtures of stabilizer states. This proves $m=1$ here. The remaining case is $S=0$.

For one qudit, write $a_r=\operatorname{tr}(\rho A_r)=d W_\rho(r)$ where $A_r=T_r A_0 T_r^\dagger$ and $A_0|x\rangle=|-x\rangle$. Each $A_r$ is a Hermitian unitary. Indeed $A_0=d^{-1}\sum_u T_u$ by summing the phases in the position basis, and $T_r T_u T_r^\dagger=\omega^{-[u,r]}T_u$. Directly,
$$
 a_{p,q}=\sum_{x\in\mathbb F_d}\omega^{2px}\rho_{q-x,q+x},\qquad
 \sum a_r=d,\qquad \sum a_r^2=d\,\operatorname{tr}(\rho^2).
$$
Thus a nonnegative Wigner function forces the midpoint inequality
$$
 |\rho_{ij}|\le \rho_{(i+j)/2,(i+j)/2}. \tag{1}
$$
This uses the modulus bound by the constant Fourier coefficient for a nonnegative function on a row.

## 2. Two large coherences in a single split

Suppose $S=0$ and a stabilizer vector has squared overlap $1-e>1-1/(2d)$. Move the vector to the joint computational origin by a Clifford. Let the amplitude at zero have modulus $A=\sqrt{1-e}$. Choose a largest amplitude away from the origin and then a largest one outside its line through zero. Both are nonzero, since support in a line gives a nontrivial stabilizer. Use their coordinates as a basis of the position space, a linear relabelling implemented by a Clifford. Let $B=|\psi_{10}|$ and $C=|\psi_{01}|$ in this basis.

For the first reduction, (1) at indices 0 and 1 would imply
$$
 AB\le\sum_y|\psi_{1/2,y}|^2+
       \sum_{y\ne0}|\psi_{0y}\psi_{1y}|
 \le B\sqrt{(2d-1)e}.
$$
In the last inequality take out $B$ from each product and sum the moduli at the distinct positions $(1/2,y)$ and $(0,y)$ with the latter restricted to $y\ne0$. For the second reduction use $|\psi_{x,1/2}|,|\psi_{x,1}|\le C$ and the distinct positions $(x,1/2)$ and $(x,0)$ with $x\ne0$ in the latter set. This gives $AC\le C\sqrt{(2d-1)e}$. Each inequality contradicts $A^2>(2d-1)e$. Thus both planes are negative. This proves the second assertion of Theorem 1.

## 3. A nearly pure Wigner-positive reduction

We need a small mixed-state observation. Suppose $a_r\ge0$ for a one-qudit density matrix and $\operatorname{tr}(\rho^2)\ge1-2\varepsilon$ with $0\le\varepsilon\le1/500$. Then **some Pauli outcome has probability at least $0.92^2$**.

Indeed set $H=\{r:a_r\ge0.98\}$. Since $\sum a_r(1-a_r)\le2\varepsilon d$ and $a_r\le1$, we have $|H|\ge(1-100\varepsilon)d\ge0.8d$. For $r,s\in H$ use a purification vector $\xi$ and let the parities act on the given factor. Both $A_r\xi,A_s\xi$ are within $0.2$ of $\xi$, so their inner product has real part at least $1-0.4^2/2=0.92$. A product of two parities is a phase times $T_{2(r-s)}$. Weyl Parseval therefore gives
$$
 |H-H|\le d\,\operatorname{tr}(\rho^2)/0.92^2<1.2d\le3|H|/2 .
$$
For completeness, $H-H$ is then a subgroup. For $b,c\in H$ both $H-b,H-c$ are contained in $H-H$, so their intersection has more than $|H|/2$ elements. Hence each difference occurs as an outgoing difference from more than half the elements of $H$. Any two differences have a common starting point and their difference belongs to $H-H$. The subgroup has size at least $0.8d>1$ and less than $d^2$, so it is a line. Doubling preserves this line. The sum of squared Weyl expectations over the line is $d$ times the sum of squared outcome probabilities of its generator. Every modulus is at least $0.92$, so the largest probability is at least $0.92^2$, as claimed.

## 4. A neighborhood of each Pauli eigenspace

Take $S=0$ and put the specified outcome at row zero by a Clifford. Write $|\psi\rangle=\sum_x |x\rangle|\phi_x\rangle$ and $p_x=\|\phi_x\|^2$, $p_0=1-\varepsilon$ with $\varepsilon\le\varepsilon_d$. Choose $x\ne0$ with $p_x$ maximal among the nonzero indices. It is positive. For $v\in\mathbb F_d^2$ apply the controlled displacement
$$
 C_v=\sum_j |j\rangle\langle j|\otimes T_{jv}.
$$
This is Clifford since the first shift acquires $T_v$, the first phase operator is fixed and a second-factor Pauli acquires a linear phase on the first factor. Weyl orthogonality gives
$$
 \frac1{d^2}\sum_v|\langle\phi_0,T_{xv}\phi_x\rangle|^2=p_0p_x/d .
$$
Since $p_x\le\varepsilon<p_0/d$, one choice gives modulus strictly above $p_x\ge p_{x/2}$. By (1) the first reduction is negative in that split.

If the second reduction $\rho$ is negative too, we are done. Otherwise it is Wigner-positive, and $\operatorname{tr}(\rho^2)\ge p_0^2\ge1-2\varepsilon$ by its row decomposition. By §3 change just the second basis by a Clifford so that the probability at column zero is at least $0.92^2$. In the resulting coordinates set
$$
 A=|\psi_{00}|,\qquad b_y=|\psi_{0y}|\ (y\ne0),\quad
 r_y=\sum_{j\ne0}|\psi_{jy}|^2,\qquad E=\sum_{y\ne0}b_y^2.
$$
Then $A^2\ge0.92^2-\varepsilon>0.84,\ \sqrt E<0.4$. Applying (1) to this same Wigner-positive reduction gives for $y\ne0$
$$
 A b_y\le b_{y/2}^2+r_{y/2}+\sqrt{r_0r_y}.
$$
Taking the Euclidean norm and using $\sum r_y=\varepsilon$ yields
$A\sqrt E\le E+\varepsilon+\sqrt{r_0(\varepsilon-r_0)}\le E+3\varepsilon/2$.
Since $A-\sqrt E>1/2$, $\sqrt E\le3\varepsilon$. The total squared mass away from the joint origin is then at most
$$
 \varepsilon+9\varepsilon^2\le(1+9/500)/(3d)<1/(2d).
$$
Section 2 now gives a simultaneous negative pair, possibly in a different split. This proves Theorem 1.

## 5. An exponential estimate uniform over all splittings

In one fixed split generate a Haar vector by normalizing a $d\times d$ array of independent circular complex Gaussians of variance one, with rows $g_x$. Put $N=\sum_x\|g_x\|^2$. Consider only the $d$ parity expectations along $q=0$ of the first reduction. Before division by $N$ they have the form
$$
 L_p=\|g_0\|^2+2\operatorname{Re}\sum_{x=1}^{(d-1)/2}
          \omega^{2px}\langle g_x,g_{-x}\rangle .
$$
Condition on $g_0$ and the positive-index rows. The displayed inner products are independent circular Gaussians of variances $\|g_x\|^2$. On the event that $\|g_0\|^2\le5d/4$ and each such variance is at least $d/2$, their real Fourier sum has covariance bounded below by
$$
 d\sum_{x=1}^{(d-1)/2}\cos(4\pi(p-p')x/d)
 =\frac{d^2}{2}(\mathbf 1_{p=p'}-1/d)
$$
in positive semidefinite order. Indeed each cosine matrix is a sum of two rank-one positive semidefinite matrices. Thus conditionally in law
$$
 L_p=\|g_0\|^2+R_p+\frac d{\sqrt2}(G_p-\bar G),
$$
with independent standard real normals $G_p$, their arithmetic mean $\bar G$, and an independent centered Gaussian vector $R$ summing to zero (subtract the covariances, both of which kill constants).

If all $L_p>-d/10$ and $\bar G\ge-1/5$, every $G_p$ must exceed
$-1/5-\sqrt2(\|g_0\|^2+d/10+R_p)/d$. Conditional on $R$, drop the mean constraint after this implication. Independence and log-concavity of $\Phi$ bound the probability by $\Phi(1/5+27\sqrt2/20)^d$, since the $R_p$ sum to zero. The lower tail of $\bar G$ costs at most $e^{-d/50}$. The log-concavity used here also follows by differentiating twice, since $x\Phi(x)+\Phi'(x)=\int_{-\infty}^x(x-t)\Phi'(t)\,dt>0$.

The discarded row events cost at most the first two terms in the brackets of $B_d$ by the exponential-sum Chernoff bound (for $k$ unit exponentials at $kt$, the relevant tail is at most $\exp[-k(t-1-\log t)]$). The event $N>2d^2$ costs the term outside the brackets just once, as the norm is common to all unitary changes of basis. Otherwise a value $L_p\le-d/10$ gives $L_p/(dN)\le-1/(20d^2)$.

Finally there are $(d^4-1)d^3$ ordered symplectic pairs of vectors with pairing one, and $(d^2-1)d$ in each plane. Take a union bound over the $d^2(d^2+1)$ planes, using unitary invariance. This proves Theorem 2.

For related questions, [White and Wilson](https://arxiv.org/abs/2011.13937) study mana for random states and [Gross, Nezami and Walter](https://arxiv.org/abs/1712.08628) give a robust Hudson theorem for pure states. Here the small-deficit step is for an exactly Wigner-positive **mixed** reduction, and the random-state conclusion requires a negative value for every symplectic plane at once. Neither argument excludes an exceptional pure state with trivial stabilizer outside the neighborhoods in Theorem 1.

## 6. An absent outcome on two qutrits

**Theorem 3.** For $d=3$ the equality also holds whenever any nonidentity Pauli has a missing outcome, with no assumption on the balance of the other two probabilities.

Reduce to $S=0$. By Clifford covariance and affine relabelling write the vector as
$$
 \sqrt p\,|0\rangle|a\rangle+\sqrt{1-p}\,|1\rangle|b\rangle,
 \qquad 0<p<1,\qquad \|a\|=\|b\|=1.
$$
If either row is a nonstabilizer, call that row $a$. It has a strictly negative parity expectation by Hudson. The other row has at least one nonpositive parity expectation, since it either has negativity or is a stabilizer with Wigner function supported on a line. Apply $C_v$ from §4 to align these two parity tests, replacing $b$ by $T_v b$. The second reduction is therefore negative at their common point.

For a qutrit parity the negative eigenspace has dimension one. The squared projections of $a$ and $T_v b$ on this line are respectively greater than $1/2$ and at least $1/2$. They cannot be orthogonal by Bessel's inequality. The first reduction thus has a nonzero $(0,1)$ entry with zero probability at its midpoint $2$. By (1) both reductions are negative in this split.

If both rows are stabilizer states in the same Pauli basis, sending that basis to the computational basis leaves support on two points, contradicting $S=0$. Otherwise relabel so that $p\ge1/2$ and move $a$ to the computational origin. The other basis is unbiased to this one because its generator has a nonzero shift, which cycles all three amplitudes with unit-modulus multipliers. Thus the support is the origin together with three points $(1,j)$ of equal amplitude modulus $B=\sqrt{(1-p)/3}$. The invertible map $(x,y)\mapsto(x-y,y)$ sends these three points to $(1,0),(0,1),(2,2)$. In each reduction the modulus of the $(0,1)$ entry is $\sqrt p\,B>B^2$, while the midpoint has weight $B^2$. This finishes the proof.

### Finite check

The accompanying check considers the $87\,381$ rays obtained by taking nine entries in $\{0,1,\omega,\omega^2\}$, removing the zero vector and setting the first nonzero entry to one up to a common phase. It computes $18\|\psi\|^2 W$ with integers before normalization. Membership of a Pauli label in $S$ is equivalent to invariance of $W$ under the corresponding translation by covariance and invertibility of the Weyl transform. The number of lines in $S$ is therefore $0,1$ or $4$. The check evaluates every one of the 45 unordered complementary plane pairs. It finds respectively $360$, $1080$, $85941$ rays with $m=0,1,2$ and no disagreement. This covers only that discrete set. Even in dimension three, arbitrary amplitudes with every Pauli outcome present are outside Theorem 3.
