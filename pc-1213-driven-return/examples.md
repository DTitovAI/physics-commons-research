# Tests of the driven correspondence

## 1. Two protected phases in a disordered half-line

Index cells by $j\ge0$ and use two channels $(a_j,b_j)$ with chiralities $+,-$. Let $R_\alpha$ be the real two-channel rotation $(a,b)\mapsto(c_\alpha a-s_\alpha b,s_\alpha a+c_\alpha b)$, $c_\alpha=\cos\alpha$, $s_\alpha=\sin\alpha$. Use the half-step
$$
                 F=R_\theta K D R_\phi,\qquad 0<\phi<\pi/4,\quad \phi<\theta<\pi/2-\phi.
$$
Here the angles are fixed. The permutation $D$ sends the first channel left by one and the second right by one, with the departing $a_0$ becoming $b_0$. It is a product of onsite exchanges and pair exchanges across bonds (first exchange onsite, then exchange $b_{j+1}$ with $a_j$). On the whole line the reflection is absent. The phase plate $K$ sends $(a_j,b_j)$ to $(e^{i\gamma_j |a_j|^2}a_j,b_j)$ with any bounded real sequence $\gamma_j$, of arbitrarily large bound and without spatial periodicity. Each listed action and its inverse are local. Norm preservation and phase equivariance are immediate. The laws also allow a continuous, nonsmooth phase dependence if the maps retain the Lipschitz and derivative-at-zero properties of the theorem.

Launch only $a$. The entries just before $K$ are $A_j=c_\phi a_{j+1}$, $B_0=c_\phi a_0$ and $B_j=s_\phi a_{j-1}$ for $j\ge1$. The unwanted output vanishes exactly when
$$
 e^{i\gamma_j|A_j|^2} A_j=\rho B_j,\qquad
 \rho=-\cot\theta \text{ for }U=+1,\quad \rho=\tan\theta \text{ for }U=-1.
$$
For any seed $a_0$, these determine all later entries by $A_j=\rho B_j\exp(-i\gamma_j|\rho B_j|^2)$. In particular
$$
 |a_{2q}|=|\rho\tan\phi|^q|a_0|,\qquad
 |a_{2q+1}|=|\rho|\,|\rho\tan\phi|^q|a_0|,\qquad
 |a_0|^2=P\frac{1-|\rho\tan\phi|^2}{1+|\rho|^2}.
$$
Both modes exist at every power $P$. Power generally changes in a given cell during the cycle. A single, time-independent frequency profile is not used. The phases along the tail can change strongly with input power.

On the whole line the projected minus and plus outputs have lower bounds
$$
 s_\theta c_\phi-c_\theta s_\phi,\qquad c_\theta c_\phi-s_\theta s_\phi
$$
times the input norm by the reverse triangle inequality. These constants are independent of all phase strengths. On the half-line use inputs zero at site 0. The two linear blocks are positive multiples of the backward shift plus a smaller forward shift and one boundary row. Turn off the smaller term continuously before computing the index (the factored perturbation of the backward shift has invertible multiplier by the Neumann series). Each index is one. Thus both phases persist under symmetry-preserving drive perturbations within the hypotheses even when the recursion is lost. The full period is (1) of [proof.md](proof.md), so inversion of the phase plate in the second half is required.

For $\theta=\phi$ the $+1$ ratio has modulus one and the solution is no longer square summable. For $\theta<\phi$ the same recursion shows the absence of any nonzero $+1$ mode launched entirely in $a$. For $\theta=\pi/2-\phi$ the $-1$ branch reaches its own threshold. This checks the order of the two signs. Taking multiple copies gives higher indices and orthogonal rays, even after local coupling that preserves the assumptions.

## 2. A nonlinear bulk obstruction with unchanged low-power index

Compare two drives with the same derivative at zero. Let $F=C D$ in the same geometry. At each cell $C$ is a rotation by angle
$$
 \beta(p)=\arctan\big(1/\sqrt{1+p}\big),\qquad p=|a|^2+|b|^2 .
$$
It is reversible by preservation of $p$. On every bounded power interval the projected minus output on a bulk $a$ input has lower bound $\sin\beta(R^2)>0$. There is **no** finite ceiling here. Indeed at $j\ge1$ the incoming second component vanishes, and zero minus output forces $a_{j+1}=0$. At the boundary the rotation depends only on total power, giving the unique ratio $a_1/a_0=-\cot\beta(P)$.

To see what can fail when the nonlinear gap is lost, change only the bulk gate away from the boundary to a rotation $\beta(p)$ that vanishes at a positive $p_*$ and is nonzero near zero. A single bulk pulse of power $p_*$ then has zero projected minus output. Its translates are exact escaping normalized zeros for the corresponding exterior test if placed sufficiently far inside. The low-power block and its index can be kept identical. This exhibits loss of compactness. Existence of another boundary mode is a separate issue; this example does not show its disappearance.

## 3. A full-period index invisible in the final bulk map

On every cell of an infinite line, multiply $a_j$ by $e^{i\theta}$ and $b_j$ by $e^{-i\theta}$. In a second layer multiply $b_j,a_{j+1}$ by $e^{i\theta},e^{-i\theta}$ respectively. Both loops are in $SU(2)$ and contract. The net linear product is the identity. On the right half-chain one unmatched $a_0$ acquires $e^{i\theta}$. Add a third layer of nonlinear plates multiplying each channel amplitude $z$ by
$$
             \exp(i\chi_j(|z|^2)),\qquad
 \chi_j(p)=d_j(1-e^{-M_j p}),\quad |d_j|\le\pi/2,\quad 0<M_j\le M.
$$
Disorder and arbitrarily large finite $M$ are allowed. The final whole-line map is exactly the same as for the plates alone. Use $\zeta=-1$. Away from the wall the return residual has norm at least $\sqrt2$ times input norm at every power, by the angle range. The plate-only drive has index zero and no such return. The three-layer drive has index one. At power $P$, $a_0$ alone at $\theta=\pi-\chi_0(P)$ returns with phase $-1$. This branch survives in the signed count under admissible mixing. Its crossing is positive by direct differentiation of the phase.

As a multistate test, adjoin a trivial pair of channels at every cell and at the boundary alone act on that pair by $\operatorname{diag}(e^{i\theta},e^{-i\theta})$. Give each of the two extra channels the plate rule above with zero coefficient at the wall. With $d_0=0$ on the original returning channel as well, there are at least three distinct pure-channel rays at $\theta=\pi$ at every power. A small generic detuning of the three plate phases separates their pure-channel solutions in setting. Superpositions may give further solutions. The additional winding signs sum to zero in the linear limit. This illustrates why the signed invariant need not enumerate all nonlinear states.

A single opposite winding phase on the boundary channel, without an accompanying partner, could cancel the original unmatched factor. Its loop does not contract. This tests the necessity of specifying admissible core layers in [the setting-loop result](loop.md).
