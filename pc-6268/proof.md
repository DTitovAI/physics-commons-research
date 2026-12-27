# The cyclic representation on the prime lift of a Reeb iterate

Denis Titov · [PC-6268](https://openrsi.foundation/openrsi-physics/commons/p/PC-006268/)

## 1. Result

Let $x$ be simple and $x^k$ isolated as in the question. Use the prescribed iterated trivialization and Hamiltonian lift. All groups are local and have rational coefficients. Write $G=\mathbb Z/k$, $V=HF_*(\varphi^k)$, with the cyclic action by time translation **including its orientation-line map**. In the convention $W[-1]_j=W_{j-1}$, we prove
$$
 CH_*(x^k)\simeq V^G,\qquad
 SH_*(x^k)\simeq V^G\oplus V^G[-1].
$$
The isomorphisms here are of graded vector spaces. The underlying representation calculation is on ordinary local symplectic homology upstairs. We do not require a canonical splitting or a simultaneous choice of regular equivariant Floer data.

Use [Çineli, Ginzburg and Gürel (CGG), §2.4](https://arxiv.org/pdf/2410.13093#page=17). Write $y$ for the simple orbit on the $k$-fold cyclic cover of the isolating tube. By Lemma 2.9, $SH_*(x^k)=SH_*(y)^G$. By (2.10) downstairs, $SH_*(x^k)$ has Hilbert polynomial $(1+t)$ times that of $CH_*(x^k)$. By the prime comparison [Fender, Theorem 1.1](https://arxiv.org/pdf/2010.01438), equivalently CGG (2.16) upstairs, the graded dimension of $SH_*(y)$ equals that of $V\oplus V[-1]$ before taking invariants.

It thus suffices to compute the deck representation on $SH_*(y)$. We will obtain a two-step filtration. The prime dimension formula eliminates the only possible connecting map. The device to obtain this filtration is to compensate the deck transformation by time translation **before** perturbing the phase circle. This permits a perturbation with just two phase values for every $k$.

## 2. A deck-periodic suspension

Normalize the lifted period to one by a positive constant rescaling of the form. Use tube coordinates $(\theta,z)\in\mathbb R/\mathbb Z\times B$ upstairs, with angle equal to time on the core, and take the deck generator $D(\theta,z)=(\theta-\delta,z)$ where $\delta=1/k$. These coordinates can be taken by lifting from downstairs, with the specified transverse frame and the transverse slice tangent to the contact plane along the core. Take standard symplectic coordinates $\sigma$ for the restriction of $d\alpha$ to each slice. The parametric Darboux construction about $0$ uses periodic data downstairs, with differential the prescribed frame there. In particular, the derivative along the core of the transverse dynamics uses exactly the iterated lift. On the tube
$$
 d\alpha=\sigma-d_z H(\theta,z)\wedge d\theta,\qquad
 H(\theta+\delta,z)=H(\theta,z),\qquad H(\theta,0)=d_z H(\theta,0)=0.
$$
Indeed closedness makes the remaining mixed one-form closed on each ball, and we normalize its primitive at zero. Use $\iota_{X_H}\sigma=-d_z H$. The characteristic direction is $\partial_\theta+X_{H_\theta}$. Write $F_{b,a}$ for the transverse flow from angle $a$ to angle $b$. Thus $F_{1,0}$ is the return germ $\varphi^k$, and the time shift by $\delta$ on the Hamiltonian $H$ induces precisely the iterated cyclic action. Changing the sign chosen for the deck generator merely inverts the correspondence of generators.

For completeness we describe the symplectic deformation in the spirit of [Fender, §3](https://arxiv.org/pdf/2010.01438#page=16). In a small interval about $r=1$ use
$$
 \omega_s=(1-s)(dr\wedge d\theta+d\alpha)+s\,d(r\alpha),
 \qquad 0\le s\le1.
$$
All are deck invariant and exact. At the core the radial pairing with the characteristic is one, and the transverse restriction is standard. On each $r$-level the restriction is $(1-s+sr)d\alpha$. Thus the forms are symplectic near the core uniformly, and the characteristics of a radial Hamiltonian have the same unparametrized return maps. Take $f(r)=r+c(r-1)^2/2$ with $c>0$ small. A nearby one-periodic orbit has angular degree one, so its transverse start is fixed by the once-around return at its initial angle. These fixed points are uniformly isolated at zero, by conjugacy via $F_{\theta,0}$ over a compact interval of angles. On the core cylinders the angular speed is $f'(r)$ and hence a one-periodic orbit has $r=1$. This proves uniform isolation throughout the deformation. Local continuation is deck equivariant. Alternatively apply relative Moser on a smaller tube. The derivative of the form has primitive $(r-1)(\alpha-d\theta)$ vanishing on $r=1$, with deck-invariant Moser field. This reduces to continuation for Hamiltonians with fixed symplectic form and preserves the grading.

We may accordingly work at $s=0$, with
$$
 \omega_0=dr\wedge d\theta+\sigma-d_z H\wedge d\theta.
$$

## 3. Compensate the rotation

For an autonomous Hamiltonian in the tube, arbitrary time translation acts trivially on its **ordinary total local Floer homology**. This statement concerns the whole isolated family, including all its phases. To recall the argument, compute with a sufficiently small regular perturbation and push the data and orientation lines by time shift $b$. Identify the shifted complex's homology back by small continuation. As $b$ varies from zero to the desired shift, the map in a reference complex is constant by continuation naturality. More explicitly, over a short interval the shifted regular generators and rigid trajectories are just the translates of the original ones. The close-data continuation induces this identification, with determinant lines transported along the interval (at the constant homotopy the degree-zero continuation solutions are the trivial cylinders, and compactness and regularity give the close-data identification). Subdivide and use path independence of small local continuation. At zero the map is identity. This does not assert that shifting an iterate of a time-dependent transverse Hamiltonian acts trivially.

Consequently the action of $D$ on the original group equals the one induced by
$$
 (\mathcal A u)(t)=D u(t+\delta).
$$
If $q=\theta-t$ is phase, $\mathcal A$ just shifts its time argument. Take $g(q)=\cos(2\pi q)$ and use the Hamiltonian
$$
 f(r)+\epsilon g(\theta-t),\qquad \epsilon>0
$$
in a smaller tube, with any necessary cutoff outside it. The homotopy from zero to this perturbation preserves $\mathcal A$, which has order $k$. The induced action on homology commutes with continuation along this homotopy. Here and below this follows by applying the symmetry to Floer cylinders, mapping to the transformed auxiliary data, and then using continuation independence. The orientation maps are the ones on determinant lines, as in the cyclic construction of [Çineli and Ginzburg](https://arxiv.org/pdf/1902.06369#page=12). The tube frame used for the deck lift is pulled back from downstairs. Its deck action has identity matrix in that frame.

## 4. Two local products

The equations in the first two variables and the transverse equation are
$$
 \dot q=c(r-1),\qquad \dot r=-\epsilon g'(q),\qquad
 \dot z=(1+\dot q)X_{H_{t+q}}(z).
$$
Nearby one-periodic solutions have degree zero in $q$ and thus a real periodic lift. With $\bar q$ its mean,
$$
 \int|\dot q|^2=c\epsilon\int(q-\bar q)(g'(q)-g'(\bar q))
 \le\frac{c\epsilon\|g''\|_\infty}{4\pi^2}\int|\dot q|^2.
$$
Choose $\epsilon$ small. Only the constant phases $q_i=0,1/2$ survive for positive perturbation, with $r=1,z=0$ by transverse isolation. At zero all constant phases occur. This also verifies isolation for the entire homotopy. The two action values are separated by $2\epsilon$.

Near a constant phase choose a real branch of $q$. The following **local** time-dependent change works even for a degenerate transverse return:
$$
 \Phi_t(r,q,w)=(r,t+q,F_{t+q,t}w).
$$
It is $\delta$-periodic up to the angle translation, with $D\Phi_{t+\delta}=\Phi_t$, and exactly one-periodic. At fixed $t$ it pulls $\omega_0$ back to $dr\wedge dq+\sigma$. In fact $\partial_q$ maps to the characteristic and the maps on transverse balls are symplectic. The time derivative of the transverse entry is
$$
 X_{H_{t+q}}(F_{t+q,t}w)-dF_{t+q,t}(w) X_{H_t}(w).
$$
It follows either by substitution or by subtracting the generator of this coordinate change that the transformed Hamiltonian up to a time function is
$$
 \tfrac c2(r-1)^2+\epsilon g(q)+H_t(w).
$$
The transformed symmetry is pure time shift by $\delta$. We make no global choice of the branch around the phase circle.

Here are the grading and sign checks. At either orbit the differential on the transverse factor is $d_0 F_{t+q_i,t}$, a loop contractible as a $\delta$-periodic loop by replacing the upper endpoint by $t+s q_i$, $s\in[0,1]$. The other block is the identity in the radial and angle frames. Thus the coordinate change gives no Maslov shift, and its map on orientation lines intertwines translation. Equivalently the contraction extends the frame change over the auxiliary determinant caps respecting the rotation by $\delta$. The fact the original orbit winds in the tube causes no extra sign because we use the pulled-back trivialization throughout and define the end orientation operators in that frame. For the base Hamiltonian the critical points are nondegenerate for small positive $c,\epsilon$. Its two local lines lie in degrees 0 (saddle) and 1 (minimum) in the convex radial homology convention of CGG, by the small Hamiltonian index in a two-plane. Translation acts as $+1$ on each since the orbit and linearized data are constant in time and the translation extends to a connected circle of rotations of the orientation operator. On the transverse factor it is the actual Floer shift, including the possible minus sign for a bad iterate.

Local product Floer homology now gives $V$ and $V[-1]$ as $G$-modules. For clarity one can use regular local transverse perturbations with split almost complex structures and keep the nondegenerate base factor fixed. Cylinders split, the base component within a single window at this critical point is constant by energy, and the determinant line is the ordered tensor product of the two orientation lines. Time translation preserves their order, and return continuation can be taken split. This proves equivariance even when the regular transverse data are not themselves shift invariant. The time-dependent charts need only be defined along the local orbit tubes for this computation, since local trajectories and continuation solutions for sufficiently small auxiliary perturbations stay in those tubes.


## 5. Action filtration and descent

Fix a sufficiently small positive $\epsilon$ first. Cut the local action filtration at the midpoint of the two values, then perturb on a much smaller scale for regularity. The lower subcomplex and upper quotient have the two local homologies just computed, in the order dictated by action. Indeed as the auxiliary perturbation tends to zero, within-window trajectories have vanishing energy and cannot cross out of the isolating neighborhood of that window's single orbit. To see the energy barrier, outside disjoint small loop neighborhoods of the two orbits the norm of $\dot u-X_t(u)$ in $L^2$ has a positive lower bound for loops contained in the closed tube. Otherwise one-dimensional compactness gives a limiting solution there. Traversing a fixed positive loop-space distance in that region therefore costs positive Floer energy. The same reasoning applies to small continuation maps and homotopies, with vanishing action error. Equivalently use the local action exact triangle. The tube has a deck-invariant primitive, and the combined symmetry preserves the action. Pushing regular data by $\mathcal A$ and continuing back with error smaller than the action-gap margin gives a morphism of the filtered sequence, hence a $G$-equivariant long exact sequence on homology. Concatenations can be made with arbitrarily small error for this finite group.

The sum of dimensions of the two window groups equals $\dim SH_*(y)$ by the prime comparison in Section 1 and continuation for the total isolated family. A nonzero connecting homomorphism would decrease the total dimension by twice its rank. All connecting maps vanish. The resulting graded short exact sequences of rational $G$-modules split by averaging, so
$$
 SH_*(y)\simeq V\oplus V[-1]\quad\text{as graded }G\text{-modules}.
$$
There is also a grading check independent of the two-plane sign convention. If the two product shifts are $a,b$ and $V\ne0$, the split graded dimensions and the prime comparison imply $(t^a+t^b)P_V=(1+t)P_V$, forcing the unordered shifts to be 0 and 1. If $V=0$ all groups in question vanish.

Descent gives the asserted formula for $SH_*(x^k)$. In the Laurent polynomial ring of graded dimensions the rational local Gysin formula gives
$$
 (1+t)P_{CH(x^k)}=(1+t)P_{V^G}.
$$
Cancel $1+t$. Local groups have finite graded support, so equality of these polynomials gives exactly the required graded isomorphism for $CH$. 

The proof handles arbitrary isolated iterates. In the nondegenerate bad case the invariant part vanishes, as required. No assertion about integral descent, canonical splitting, or non-isolated iterates is made.

