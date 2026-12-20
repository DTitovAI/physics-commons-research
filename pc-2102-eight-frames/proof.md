# A deterministic mixed two-qubit conversion outside the closure of LOCC

Denis Titov · Independent researcher · [PC-2102](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2102)

## 1. Claim and strategy

**Theorem.** There exist full-rank entangled density operators $\rho,\sigma$ on two qubits such that a trace-preserving channel with eight product Kraus operators sends $\rho$ to $\sigma$, whereas even a sequence of finite-round local protocols with classical communication cannot have outputs on $\rho$ converging to $\sigma$.

The same construction covers a qubit and a qutrit in §7. This answers the mixed-to-mixed question raised by [Lin, §III](https://arxiv.org/abs/2402.08166) in the negative for SEP implying LOCC. The statement includes linked limits of local instruments in [Chitambar et al., §2](https://arxiv.org/abs/1210.4583). We use no shared entanglement beyond the one input copy. A general result on channel separation would be insufficient here. We have to exclude *all* protocols with the prescribed output on this one input.

We first specify a finite geometric certificate. Two local filters then constrain **every** product representation of the conversion to that geometry. Finally we prove a closed obstruction for local protocols. The only computer-assisted part required is a six-dimensional zero and strict polynomial or rational inequalities. [certify.py](certify.py) uses rational intervals. The decimals in its starting estimate are rational inputs to the certificate.

## 2. Eight real frames

Write $R=[n_1\ n_2\ n_3]\in SO(3)$ with rows $u^t,v^t,w^t$. All vectors below are real three-columns unless specified. Define $R(a,b,c)$ to be the proper rotation of the unit quaternion proportional to $(1,a,b,c)$, scalar first, acting by conjugation. Its matrix is

$$
\frac{1}{1+a^2+b^2+c^2}
\begin{pmatrix}
1+a^2-b^2-c^2&2(ab-c)&2(ac+b)\\
2(ab+c)&1-a^2+b^2-c^2&2(bc-a)\\
2(ac-b)&2(bc+a)&1-a^2-b^2+c^2
\end{pmatrix}.
$$

Take
$$
 A=R(-3/2,x,y),\qquad B=R(4,-3/5,z),
 \quad l_i=Ae_i\times Be_i,\quad L_i=l_il_i^t,
 \quad H=rL_1+sL_2-L_3 .
$$
Choose $(x,y,z,p,r,s)$ as the unique root in the box below of the six equations
$$
 pA_{1i}A_{2i}+(1-p)B_{1i}B_{2i}=0\ (i=1,2),\qquad
 H_{11}-H_{33}=H_{22}-H_{33}=H_{13}=H_{23}=0 . \tag{1}
$$
Set the box radius to $10^{-13}$ in each coordinate and the center to the following integers divided by $10^{22}$, in order.

~~~
8972656290700845694741
10609647216664731506304
-41840397435216840200084
2509174544314464012278
1470759191583826038040448
137250005309101890301688
~~~

Let $\mathcal R$ consist of $A D$ and $B D$ for the four diagonal sign matrices $D$ of determinant one. Give these frames weights $p/4$ and $(1-p)/4$ respectively, defining a law $\mu$. The following strict tests are certified on the whole box.

* $0<p<1$, $r,s>0$, $l_1^tl_1,l_1^tl_2,l_2^tl_3>0$.
* For a seed $R_0=A$ or $B$ and every other frame $R$,
$$
 (u-u_0)^t W_0(v-v_0)>1/20,\qquad
 W_A=\begin{pmatrix}0&-1&1\\2&0&0\\1&1&0\end{pmatrix},
 \quad W_B=\begin{pmatrix}3&32&-14\\-41&12&8\\1&2&9\end{pmatrix}. \tag{2}
$$
For $R_0 D$ use $DW_0D$ since multiplying the whole list on the right by $D$ permutes it. In particular both first and second rows distinguish all eight frames.

**Certificate procedure.** Write $f$ for the six left sides of (1) in order, $b$ for the box center, $J$ for the derivative, $C=J(b)^{-1}$. The script checks the displayed center, constructs the inverse by exact row operations and bounds $J$ on the box using interval arithmetic and first derivatives. It verifies
$$
 \|C f(b)\|_\infty<10^{-13}/4,\qquad
 \sup_q\|I-CJ(q)\|_\infty<1/4
$$
using maximum row sums over the box. Therefore $q\mapsto q-Cf(q)$ maps the closed box into itself and is a contraction. Invertibility of $C$ gives the stated root. The same interval data check the signs and (2) without rounding.

## 3. The geometry forced by two moments

Use $D_*=\operatorname{diag}(1,3,2)/20$ and $M=\mathbb E_\mu[R D_* R^t]$. Averaging the signs removes the off-diagonal entries of $\mathbb E_\mu[uv^t]$. Its diagonal is zero by (1) and $u^tv=0$. Thus
$$
 \mathbb E_\mu u=\mathbb E_\mu v=0,\qquad \mathbb E_\mu[uv^t]=0. \tag{3}
$$

**Support lemma.** Every probability law $\nu$ on $SO(3)$ with $\mathbb E_\nu[uv^t]=0$ and $\mathbb E_\nu[R D_*R^t]=M$ is supported on $\mathcal R$.

To see this, let $\Delta_i$ be the differences between the $\nu$ and $\mu$ expectations of $n_i n_i^t$. Orthogonality and the second moment give
$$
 \Delta_1+\Delta_2+\Delta_3=0,\qquad
 \Delta_1+3\Delta_2+2\Delta_3=0.
$$
Consequently they are $Z,Z,-2Z$, where $\mathrm{tr}(Z)=0$ and $Z_{12}=0$ by the first moment constraint on $uv^t$. The nonnegative function
$$
 r(l_1^tn_1)^2+s(l_2^tn_2)^2+\tfrac12(l_3^tn_3)^2
$$
has expectation difference $\mathrm{tr}(HZ)=0$ by (1). It vanishes on $\mathcal R$ and must vanish almost surely for $\nu$.

There are no more frames satisfying the three perpendicularities. The first column $n$ lies in $l_1^\perp$ and cannot be parallel to $l_2$. The second column has direction $l_2\times n$, and the third has direction $l_2-n(n^tl_2)$ for unit $n$. Thus the first direction in the projective line of $l_1^\perp$ solves
$$
 (l_2^tl_3)\|n\|^2-(n^tl_2)(n^tl_3)=0 .
$$
This quadratic is nonzero by taking $n$ also perpendicular to $l_2$. It has at most two real projective zeros. The two first columns of $A,B$ give distinct zeros since $l_1\ne0$. Each permits just the four proper sign choices. This proves the lemma.

## 4. The actual two states and channel

Use Pauli matrices $P=(X,Y,Z)$, the normalized vector $\phi=(|00\rangle+|11\rangle)/\sqrt2$, and $\phi_i=(P_i\otimes I)\phi$. Write $\Phi=|\phi\rangle\langle\phi|$. In this orthonormal basis define
$$
 \rho=(7/10)\oplus D_* ,\qquad \tau=(7/10)\oplus M .
$$
Here and below transposition on a single qubit uses the computational basis. Use positive invertible filters
$$
 S=(I+X/2)^{1/2},\qquad T=(I+Y^t/2)^{1/2},
 \qquad \sigma=(S\otimes T)\tau(S\otimes T).
$$
For every frame choose a qubit unitary $U_R$ with $U_R P_i U_R^\dagger=\sum_k R_{ki}P_k$. For the displayed quaternion use $(I-i(aX+bY+cZ))/\sqrt{1+a^2+b^2+c^2}$ and implement the right signs by Paulis. The operation $U_R\otimes\overline{U_R}$ fixes $\phi$ and acts by $R$ on the other three basis vectors. Define
$$
 K_R=\sqrt{\mu(R)}\,S U_R\otimes T\overline{U_R}.
$$
Then $\sum_R K_R\rho K_R^\dagger=\sigma$. The effect divided by its weight is
$$
 E_R=(I+u\cdot P/2)\otimes(I+v\cdot P^t/2), \tag{4}
$$
so (3) proves completeness and $\mathrm{tr}(\sigma)=1$. Both states have full rank. Overlap $7/10>1/2$ with $\Phi$ proves entanglement of $\rho,\tau$ by the product-state overlap bound. Invertible local filtering preserves entanglement in both directions after normalization. Hence $\sigma$ is entangled too.

## 5. Why another separable realization cannot evade the frames

Allow any measure of product Kraus operators $K$ with integrated effect $I$ and integrated output $\sigma$. Finite sums are included. Remove the filters on the output and write
$$
 L=(S^{-1}\otimes T^{-1})K=C_1\otimes C_2,\qquad
 d=|\det C_1\det C_2|,\qquad t=\mathrm{tr}(L\rho L^\dagger).
$$
The quantities $d,t$ are independent of the factorization. We have $\int t=1$ and $\int L\rho L^\dagger=\tau$. For any normalized maximally entangled vector $\psi$, the squared norm of $L\psi$ is at least $d$, with equality for $d>0$ precisely when its two Schmidt coefficients agree. Indeed the product of those coefficients is $d/2$ by the determinant of its coefficient matrix. Averaging the four strictly positive Bell weights gives $t\ge d$.

Write $\rho=c\Phi+(1-c)\eta$ with $c=2(7/10)-1=2/5$. The residual $\eta$ is separable since its largest Bell weight is $1/2$ at $\phi$ and it is a mixture of the three equiprobable pairs of $\Phi$ with $|\phi_i\rangle\langle\phi_i|$. Each pair is the result of dephasing the first qubit of $\Phi$ in a Pauli eigenbasis. For $L\phi$ the squared overlap with $\phi$ is at most half its squared norm plus $d/2$, by the sum of Schmidt coefficients. For the separable component the bound is half its trace. Therefore
$$
 \frac7{10}=\mathrm{tr}(\Phi\tau)
 \le\frac12\int(t+cd)\le\frac{1+c}{2}=\frac7{10}.
$$
Equality forces $t=d$ almost everywhere. A zero value forces $L=0$ by full rank. Otherwise the images of all four Bell vectors are maximally entangled with squared norm $d$. In matrix terms $C_1 P_i C_2^t/\sqrt d$ is unitary for $i=0,1,2,3$, where $P_0=I$. Thus $C_1 P_i C_1^{-1}$ is unitary for all $i$, so $C_1^\dagger C_1$ commutes with the Paulis and is scalar. The same scalar-unitary conclusion for $C_2$ follows from $i=0$.

After division by $\sqrt d$ these terms are product unitaries. The largest eigenvalue of $\rho$ is simple and the average overlap of their unitary outputs with $\Phi$ is exactly that eigenvalue. They must all fix the ray of $\phi$ almost surely, whence they have the form $U\otimes\bar U$ up to phase. With probability weights $d$ times the original measure, the Bell complement gives $\mathbb E[R D_* R^t]=M$. Expanding completeness in the Pauli basis of (4) gives $\mathbb E[uv^t]=0$. The support lemma now forces (4) from our eight frames for every nonzero Kraus term almost surely, up to its weight.

## 6. Local protocols cannot even approach this output

Normalize nonzero product effects to trace four. Write $\mathcal P$ for their compact set and $\mathcal H$ for the convex hull of the eight $E_R$. Each $E_{R_0}$ is isolated in $\mathcal P\cap\mathcal H$. In fact, for a product in this hull, its two local Bloch coordinates are the convex averages $\bar u/2,\bar v/2$ (using transposed Paulis on the second side). Its joint coefficients require $\mathbb E uv^t=\bar u\bar v^t$. If the total weight away from $R_0$ is $q$, (2) implies
$$
 q/20\le(\bar u-u_0)^tW_0(\bar v-v_0)
 \le 4\|W_0\|_{\rm op}q^2 .
$$
For the signed frames use the conjugated $W_0$. A sequence of convex combinations approaching $E_{R_0}$ has $q\to0$ since $u_0$ is a unit vector distinct from all the others (take its scalar product with the first mean). The inequality forces eventual equality. Also $I\in\mathcal H$ and $I\ne E_{R_0}$.

Suppose finite-round protocols had outputs converging to $\sigma$. Refine their branches to individual local Kraus outcomes, keeping hidden labels for analysis and splitting each communicated operation into successive local steps. Grouped outcomes can be retained as additional classical labels without changing the channel. At the leaves normalize the product maps $K$ by $\mathrm{tr}(K^\dagger K)=4$ and use their original squared Hilbert-Schmidt norm divided by four as probability. These are the probabilities on the maximally mixed input. The normalized maps form a compact set since product tensors form a closed cone in finite dimensions. A subsequence of the probability laws converges weakly. The limit integrates to the required effect and output by continuity. Section 5 then shows that the **expected distance of the normalized leaf effects to the eight-point set tends to zero** along this subsequence. Any fixed matrix norm suffices.

Every nonzero node's normalized accumulated effect is the conditional mean of its normalized descendant leaf effects, by trace preservation of the continuation. This also holds with local ancillas since the effects act on the input. If the mean leaf distance is $\epsilon$, the probability of ever encountering a node with conditional mean distance larger than $\delta$ is at most $\epsilon/\delta$, by summing over the first such nodes. Take $\delta=\sqrt\epsilon+1/m$ for subsequence index $m$. There exists a path with every such mean at most $\delta$, including the leaf. Thus all node effects on it are within $\delta$ of $\mathcal H$ by convexity, and its last effect is within $\delta$ of one of the eight points.

On each edge one party's normalized local factor stays fixed. Linear interpolation therefore stays inside $\mathcal P$ and within $\delta$ of $\mathcal H$. Pass to a subsequence with the same limiting endpoint $E_{R_0}$. Choose a small sphere around that point excluding $I$ from the ball and disjoint from $\mathcal P\cap\mathcal H$, possible by isolation. Every sufficiently late path crosses the sphere. Compactness gives a point on it in $\mathcal P\cap\mathcal H$, a contradiction. Countable branching uses the same conditional sums; equivalently one can truncate the small tail of each finite-depth tree with a vanishing input error. This rules out the linked finite-round approximations in the stated LOCC definition and even arbitrary convergent output approximations.

## 7. The mixed-target question in dimension two by three

[Chitambar and Duan, p. 4](https://arxiv.org/pdf/0811.3739#page=4) explicitly ask about $2\otimes2$ and $2\otimes3$ systems with mixed targets. Here is a full-rank example in the second dimension as well.

Embed the qubit of Bob in a qutrit by an isometry $J$ onto its first two levels. Denote the joint embedding by $V=I\otimes J$. Let $\omega=(I/2)\otimes|2\rangle\langle 2|$ use the last level of Bob. For **any** $0<e<1$ take
$$
 \rho_e=(1-e)V\rho V^\dagger+e\omega,\qquad
 \sigma_e=(1-e)V\sigma V^\dagger+e\omega .
$$
They are full rank and entangled by local projection. A separable conversion uses $V K_R V^\dagger$ and $I\otimes|2\rangle\langle 2|$. Their effects sum to the identity.

For a hypothetical sequence of local protocols with the desired limiting output, take a converging subsequence of the channels in this fixed dimension, with limit $\Lambda$. It is separable by compactness of normalized product Kraus operators as in §6. The map $D(X)=V^\dagger\Lambda(V X V^\dagger)V$ has product Kraus operators and is trace nonincreasing. Compression gives
$$
 \sigma=D(\rho)+Y,\qquad
 Y=\frac{e}{1-e}V^\dagger\Lambda(\omega)V\ge0 .
$$
The second term is separable. After removing the filters as in §5 let its trace be $b$. The filtered product branches of $D$ have total trace $1-b$ on $\rho$, so their summed determinants are at most $1-b$. The separable term contributes at most $b/2$ to the Bell overlap. The inequality of §5 becomes
$$
 7/10\le (1+c(1-b))/2 .
$$
Since $c=2/5$, this forces $b=0$, so $Y=0$ and $D(\rho)=\sigma$. Embed the qubit input, run each local protocol, and have Bob project back, replacing a flag by a fixed qubit state on failure. These deterministic local protocols have failure probabilities tending to zero because the limiting compressed output has trace one. Their outputs on $\rho$ tend to $\sigma$, contradicting §6.

## 8. Scope

This is an existence counterexample, with a computational certificate for the real parameters. No lower bound on the optimal trace-distance error is claimed beyond its strict positivity. The [registered Lean milestone](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-002102) targets the universal affirmative implication. Its [verdict](check_output.txt) records the absence of such a Lean proof. This negative solution requires mathematical review. See [review.md](review.md) for priority, checks and boundaries.
