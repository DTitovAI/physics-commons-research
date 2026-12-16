# Sharp disturbance bound and a necessary cost for records

Use the fixed exterior and binary consistency assumptions in [proof.md](proof.md), **without** vacuum return. The Hilbert space of a purification below is a mathematical representation of an output law. It adds no physical mediating field. Write $M'$ for the commutant of the exterior and set
$$
 q=1-\langle\Omega,R_\Omega\Omega\rangle,\quad
 \ell_\psi=1-\langle\psi,R_\psi\psi\rangle,\quad
 b(s)=\frac{1-\sqrt{1-s}}2,\quad 0\le s\le1 .
$$
A pure state undergoing an equal dephasing into two orthogonal branches has $\ell_\psi=1/2$. General disturbance may also include coherent rotations. A record test is given separately below.

For any normal state $\rho$ define its binary distinguishability budget on $M'$ by
$$
 D_{\rm bin}(\rho\mid\Omega)=\sup_{0\le T\le I,\ T\in M'}
 d\!\left(\rho(T)\,\middle\|\,\langle\Omega,T\Omega\rangle\right),\quad
 d(t\|p)=t\log(t/p)+(1-t)\log((1-t)/(1-p)).
$$
Use the usual limiting conventions for zero probabilities. This is a supremum over single effects. It does not require local density matrices, a split inclusion, or the finiteness of the supremum.

## 1. One local test for every input

There exists a **single** effect $T\in M'$ with
$$
              \langle\Omega,T\Omega\rangle=b(q),\qquad
              \langle\psi,T\psi\rangle\ge b(\ell_\psi)
              \quad\text{for all unit }\psi.                      \tag{4}
$$
To see this, take the isometry $V$ obtained in Section 4 of the proof. Write $a=(\langle\Omega|\otimes I)V\Omega$ and take $e=a/\|a\|$ when $a\ne0$, any unit vector otherwise. The contraction $K=(I\otimes\langle e|)V$ commutes with the exterior. Put $T=(I-\mathrm{Re}\,K)/2$. On the vacuum $\langle\Omega,K\Omega\rangle=\sqrt{1-q}$. On every unit input,
$$
 \mathrm{Re}\langle\psi,K\psi\rangle
 \le\|(\langle\psi|\otimes I)V\psi\|=\sqrt{1-\ell_\psi}.
$$
This proves (4). In particular, whenever $\ell_\psi>q$,
$$
              D_{\rm bin}(\psi\mid\Omega)\ge d(b(\ell_\psi)\|b(q)).   \tag{5}
$$
Here we used monotonicity of $d(t\|p)$ for $t\ge p$. More generally a lower bound $\ell_\psi\ge l>q$ gives the same inequality with $l$ in place of $\ell_\psi$. For a known finite budget $S$ and $l>0$, let $p_*$ be the unique $0<p_*\le b(l)$ with $d(b(l)\|p_*)=S$. Strict decrease below $b(l)$ and the endpoint limits give existence and uniqueness. Then
$$
                            q\ge4p_*(1-p_*).                         \tag{6}
$$
For $\psi=B\Omega$, $B\in M$, $\|\psi\|=1$, the simpler $b(\ell_\psi)\le\|B\|^2 b(q)$ follows by commutation. A rare remote preparation can have very large $\|B\|$ in this normalization.

**Sharpness for disturbance.** Take two qubits with exterior the first matrix algebra. Set $u_z=\sqrt{1-z}|00\rangle+\sqrt z|11\rangle$, $0<p<t\le1/2$, $\Omega=u_p$, $\psi=u_t$. The vacuum is cyclic. Apply the phase flip $\mathrm{diag}(1,-1)$ on the second qubit only. Here $q=4p(1-p)$ and $\ell_\psi=4t(1-t)$. Every effect on the second qubit acts on the two diagonal probability distributions by a binary stochastic matrix. The log-sum inequality bounds the resulting divergence by $d(t\|p)$, attained by reading the bit. Hence equality holds in (5) and (6). This proves optimality with just these operator assumptions, including the failure of any state-uniform small-disturbance conclusion as $p\downarrow0$. The saturator is coherent. No claim of sharpness for stochastic localization in a particular interacting QFT is needed. For a stochastic example, a projective readout of the second bit gives disturbance $2z(1-z)$ on $u_z$.

## 2. A branch-record bound

For a record event $C$ suppose binary consistency also holds for its joint output. It holds for the complement by subtraction. Use the direct sum of their two dilations as $V$, an isometry for the averaged law. In this representation a projection $P$ on the extra space indicates $C$. For alternative pure inputs $\psi_0,\psi_1$ put
$$
 r_i=\Pr(C\mid\psi_i),\quad \Delta=|r_1-r_0|,\quad
 \rho=\tfrac12(|\psi_0\rangle\langle\psi_0|+|\psi_1\rangle\langle\psi_1|).
$$
With $T$ constructed using this $V$,
$$
 \rho(T)\ \ge\ h(\Delta):=\frac{1-\cos(\tfrac12\arcsin\Delta)}2 .   \tag{7}
$$
Indeed let $\alpha_i=\arcsin\sqrt{r_i}$ and $\beta=\arcsin\|Pe\|$. Resolve the overlap between $V\psi_i$ and $\psi_i\otimes e$ in the two orthogonal record subspaces. By Cauchy–Schwarz its real part is at most $\cos(\alpha_i-\beta)$. Their average is at most $\cos((\alpha_1-\alpha_0)/2)$. Also
$$
 \Delta=|\sin(\alpha_1+\alpha_0)\sin(\alpha_1-\alpha_0)|
           \le |\sin(\alpha_1-\alpha_0)|.
$$
This proves (7). Therefore if $h(\Delta)>b(q)$, then
$$
 D_{\rm bin}(\rho\mid\Omega)\ge d(h(\Delta)\|b(q)).
$$
The inversion in (6) applies with $h(\Delta)$ replacing $b(l)$. The bound remains true with total variation distance in place of $\Delta$ if the preparation test holds for all events, by taking the supremum and using continuity. The event projection and test effect may then vary. The inequality controls information about actual alternatives independently of whether a ray moved coherently.

## 3. Sharp cost for an actual measurement

There is a complementary budget for which the **record bound itself is sharp**. Assume a finite $C\ge1$ such that
$$
            \rho(X)\le C\langle\Omega,X\Omega\rangle
            \quad\text{for every positive } X\in M'.
$$
Here $C$ denotes a number, not an event. This is a quantitative restriction on the tested alternatives relative to the vacuum, not an extra postulate for the exact no-go theorem. It holds for example if $\psi_i=B_i\Omega$ with $B_i\in M$ and the average of $\|B_i\|^2$ at most $C$. Apply it to the very same $T$ as in (7). Since $b(q)$ is increasing, the result is
$$
    b(q)\ge h(\Delta)/C,\qquad
    q\ge 4\,\frac{h(\Delta)}C\left(1-\frac{h(\Delta)}C\right).       \tag{8}
$$
For perfect discrimination $h(1)=(1-1/\sqrt2)/2$. For large $C$ the cost can be small. A mere assertion of finite energy imposes no known universal value of $C$ here.

**Attainment for every $C\ge1$ and $0\le\Delta\le1$.** Set $s=1/C$ and $\alpha=\tfrac12\arcsin\Delta$. Take two copies of a four-level space with the full matrix algebra of the first as exterior. This algebra contains a unital two-by-two matrix algebra. Take
$$
 \Omega=\sum_j\sqrt{p_j}|jj\rangle,\quad
 p=(s/2,s/2,(1-s)/2,(1-s)/2),\qquad
 \psi_0=|00\rangle,\quad \psi_1=|11\rangle .
$$
For $C=1$ use two levels and omit the last two entries in everything below. All remaining weights are positive, so the vacuum is cyclic. On the commutant the equally weighted pair has probability vector $(1/2,1/2,0,0)$ with idle entries omitted as needed. Its least domination constant is exactly $C$, attained by the projection onto the active levels.

Write $e(\beta)=(\cos\beta,\sin\beta)$, and attach to each second-system basis label the unit vector
$$
  e_0=e(\pi/4-\alpha),\qquad e_1=e(\pi/4+\alpha),\qquad
  e_j=e(\pi/4)\quad(j\ge2).
$$
Explicitly the two outcome operators are diagonal, multiplying $|ij\rangle$ by the respective components of $e_j$. Their squares sum to identity and they commute with the exterior. They therefore give consistent joint outputs and fix the exterior marginal on average. Reading the second component gives probability gap $\sin(2\alpha)=\Delta$. In the vacuum the vector of diagonal expectations of the two operators is
$$
                 \sum_j p_j e_j=(1-s+s\cos\alpha)e(\pi/4).
$$
Consequently $\sqrt{1-q}=1-s+s\cos\alpha$ and $b(q)=s h(\Delta)$, equality in (8). At $\Delta=1$ the two outcomes project any superposition in the active two-ray span onto its branches with the Born probabilities. For $C=1$ this costs exactly $q=1/2$. This is an instrument with a genuine selective effect. The two-dimensional outcome space is just notation for two diagonal maps. Attainment is established in the operator class, with no claim that this instrument is a relativistic field model.

## 4. Energy and spacetime limitations

If the standard field Hamiltonian has ground energy zero and $H\ge m(I-|\Omega\rangle\langle\Omega|)$ with $m>0$, the vacuum energy cost on the tested deformation is at least $m q$. Equations (6) through (8) give a lower bound in energy units for a specified state or pair with a bounded budget. This is a finite-experiment statement. Dividing by the tested four-volume gives an average over that region. No independent increments, asymptotic rate or mass gap in all QFTs is inferred.

A separate sufficient criterion for exact return is useful when discussing boosts. Suppose the vacuum output for every Lorentz transform of a bounded experiment transforms covariantly, including the transformation of the initial surface. Suppose its energy in **one fixed frame** is uniformly bounded over these boosts. The mean four-momentum then vanishes. Indeed finite energy and the spectrum condition give a mean in the closed forward cone, and the energies of opposite boosts of rapidity $s$ add to $2\cosh(s)$ times the original mean energy. A unique zero-energy ground state now gives vacuum return. This uniform bound is stronger than finiteness for each individual orientation, or a bound measured in each experiment's own rest frame. Finiteness alone does not imply it.

For a sequence of models on the same sector, vanishing vacuum leakage forces vanishing disturbance on each fixed input by Section 5 of [proof.md](proof.md). For varying inputs the binary bound controls the tradeoff. A nonzero finite production rate, a diverging distinguishability budget, or a massless theory cannot be replaced by the exact vacuum hypothesis without further work.
