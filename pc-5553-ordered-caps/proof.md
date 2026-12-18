# Exact simulation with ordered caps and a limitation of nested local responses

Denis Titov · Independent researcher · [PC-5553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5553)

## Results and scope

Take a known Schmidt state $\cos\theta\,|00\rangle+\sin\theta\,|11\rangle$, $0<\theta<\pi/4$. Use

$$
\lambda=\tan\theta,\quad p=\frac{\lambda^2}{1+\lambda^2},\quad
c=\cos(2\theta)=1-2p,\quad s=\sin(2\theta),\quad \delta=1-c=2p .
$$

Each fresh PR box gives uniform bit shares of the product of its two input bits. Shared randomness independent of settings, local randomization and local adaptive processing are free. Every trial produces outputs. All costs below are **worst-case** counts of independent PR boxes.

1. **All settings.** Put $K=1+\lceil\log_2(1/s)\rceil$ and $b=\lceil\log_2 K\rceil$. An exact simulation uses at most $107K-1$ parallel calls, or at most $214b+106$ calls with adaptation. This improves the weak-entanglement growth of the parallel bound $128\cot^4\theta$ of [Tang, Wang and Bai](https://arxiv.org/abs/2610.32319). Adaptation gives $O(1+\log\log(1/\theta))$ as $\theta\downarrow0$.
2. **Restricted converse.** In an input-independent branch decomposition with local weight $c$, suppose Bob's local minus events are nested on one specified meridian. The other branch needs $\Omega(\log\log(1/\theta))$ calls even with adaptation. The construction in part 1 belongs to this class. A quantitative tradeoff also applies with nonzero local coincidences.
3. **Changing the local law.** For $0<\lambda\le 1/1024$, the exact minimum is **one** call on the following continuous menu. After relabeling each measurement to the northern hemisphere, its polar angle $\alpha$ must satisfy $\alpha=0$ or $\tan(\alpha/2)\in[8\lambda,1]$. Both parties may freely choose their azimuths. This menu includes the finite settings used in the converse. A direct extension of the converse from that finite test to general protocols would therefore fail.

The unrestricted question about two calls remains open. The first two statements concern complete measurement sets. The third concerns a restricted set with a different simulation. See the [comparison with earlier work](review.md).

## 1. An upper bound for all projective settings

### 1.1 Separating the local part

Write $Z=(0,0,1)$ and $T=\operatorname{diag}(s,-s,1)$. Projective settings are Bloch vectors $x,y$ with binary outputs. The three moments specifying their law are $cx_z$, $cy_z$ and $x\cdot Ty$, by the Pauli expansion of the state.

We use the local and residual split underlying [Renner and Quintino](https://arxiv.org/abs/2207.12457) and [Tang, Wang and Bai](https://arxiv.org/abs/2610.32319). Here is a derivation in hemisphere coordinates. Let $\mu$ be uniform probability on the northern hemisphere, so that

$$
\omega=(\sqrt{1-z^2}\cos\phi,\sqrt{1-z^2}\sin\phi,z),\qquad
d\mu=dz\,d\phi/(2\pi),\qquad 0\le z\le 1 .
$$

Set $U=Tx\cdot\omega$, $q=\max(-cz,\min(cz,U))$. With probability $c$ sample a shared $\omega$ with density $2z$ relative to $\mu$. Alice returns a sign of conditional mean $q/(cz)$ and Bob returns $\operatorname{sgn}(y\cdot\omega)$. Zero denominators on null sets may be assigned arbitrary valid responses. Use $\operatorname{sgn}(0)=1$.

With probability $\delta$, the target is instead a pair of fair signs whose product is $\operatorname{sgn}(U)\operatorname{sgn}(y\cdot\omega)$ averaged over

$$
 f_x(\omega)=\frac{2}{\delta}(|U|-cz)_+,\qquad h_+=\max(h,0).
$$

Indeed, evenness under inversion and spherical symmetry give $\int |l\cdot\omega|\,d\mu=\|l\|/2$ and $\int\omega\operatorname{sgn}(y\cdot\omega)\,d\mu=y/2$. We have $\|Tx\pm cZ\|=1\pm cx_z$. The difference of $|U+cz|,|U-cz|$ is $2q$, and their sum is $2cz+2(|U|-cz)_+$. Thus $2\int q\,d\mu=cx_z$ and $\int f_x\,d\mu=1$. Bob's mean is $2c\int z\operatorname{sgn}(y\cdot\omega)\,d\mu=cy_z$. The correlation combines the two terms $q$ and $U-q$ to give $2\int U\operatorname{sgn}(y\cdot\omega)\,d\mu=x\cdot Ty$.

### 1.2 Rescale first

The remaining task is to let Alice select a point with law $f_x\,d\mu$ whose Bob sign can be read in shares. Reverse $x$ and restore Alice's output sign when needed, so $w=x_z\ge 0$. Write $a=\sqrt{1-w^2}$ and let $\zeta$ be the azimuth of $Tx$ (arbitrary on the axis).

Use the heights $H_j=2^{-j}$, $0\le j<K$. Choose the **smallest available height** $H$ at least $\min(1,2s/a)$, with $H=1$ at $a=0$. These are state-dependent levels, and Alice alone chooses the level. Then $Ha/s\le4$. For $a>2s$ we have $w<c$ and the support requires

$$
(c-w)z\le sa\sqrt{1-z^2},\qquad
z\le\frac{sa}{1-cw}\le\frac{2s}{a}.
$$

Here $(c-w)^2+s^2a^2=(1-cw)^2$ and $1-cw\ge 1-w\ge a^2/2$. All other settings use $H=1$. Thus rescaling $z=Ht$ loses no mass.

On the unit cylinder with probability measure $dt\,d\phi/(2\pi)$ the normalized density $G=H f_x(Ht,\phi)$ is

$$
 G=(A V+D t)_++(-A V-E t)_+,\qquad
 V=\sqrt{1-H^2t^2}\cos(\phi-\zeta),
$$

$$
 A=2(1+c)Ha/s,\qquad D=2H^2(w-c)/\delta,\qquad E=2H^2(w+c)/\delta .
$$

The positive terms have disjoint support. We have $A\le16$, $D\le2$, $E\ge0$. Whenever $D>0$, $a<s$ gives $A\le4$. Consequently $G\le16$.

### 1.3 A fixed shared list on the cylinder

Let $\eta=1/512$. There are seven fixed probability densities $g$ such that, for each setting, one of them satisfies $G\ge\eta g$ everywhere up to null sets.

* If $a\ge s/2$, then $A\ge1$ by the choice of height. Use one of six equispaced azimuth centers nearest to $\zeta$. Take $g$ uniform on the region $t\le1/16$ within $\pi/6$ of that center. Its measure is $1/96$. There $\cos(\phi-\zeta)\ge1/2$, $\sqrt{1-H^2t^2}\ge7/8$ and $-D/A=H(c-w)/(sa)\le Ha/s\le4$, using $c-w\le1-w\le a^2$. Hence $G\ge 7/16-4/16=3/16=96\eta$.
* If $a<s/2$, then $H=1$, $A\le2$ and $D\ge1$ because $1-w\le a^2$ and $\delta\ge s^2/2$. Use $g$ uniform on $t\ge15/16$, with all azimuths. Here $G\ge15/16-\sqrt{31}/8>3/16>16\eta$.

Generate 100 independent uniform proposals and seven independent backups, one from each fixed $g$, using shared randomness. All are cylinder points. For Alice's chosen $g$, independently accept each proposal with probability $(G-\eta g)/16$ at the proposal point. Conditional on success the first accepted proposal has density $(G-\eta g)/(1-\eta)$. The failure probability is

$$
 r_*=\left(1-\frac{1-\eta}{16}\right)^{100}=(7681/8192)^{100}<\eta
$$

by integer comparison. Alice first uses her chosen backup directly with probability $(\eta-r_*)/(1-r_*)$. Otherwise she uses the trials, falling back to that backup if all fail. The total backup probability equals $\eta$. This proves the exact density $G$ with 107 slots and no discarded trials. The backup points are independent of the choice to use them.

Crucially, use **the same 107 cylinder points at every height**. Their joint law is independent of the settings. For any fixed Alice setting only its chosen height matters to the sampling calculation. The coupling between heights will reduce the readout cost.

### 1.4 Reading Bob's bit

Encode a minus sign as 1. With $n$ Bob bits $B_i$ and Alice's desired index $I$, the identity

$$
 B_I=B_1\oplus\bigoplus_{i=2}^n [I=i]\,(B_i\oplus B_1)
$$

gives XOR shares of the selected bit using $n-1$ parallel calls. Bob includes $B_1$ locally. Applied to all height-slot pairs this costs $107K-1$.

For the adaptive version, fix a slot $(t,\phi)$. As a function of the level $j$, Bob's sign is that of

$$
 (y_x\cos\phi+y_y\sin\phi)\sqrt{1-H_j^2t^2}+y_z H_jt .
$$

It changes at most once. Divide by the square root and use monotonicity of $z/\sqrt{1-z^2}$. The endpoint $t=1$ can be excluded from all draws. A tie gives the positive sign throughout any identically zero sequence. Thus Bob's bit is a constant XOR $[j\ge h]$ with a private threshold $1\le h<K$, or a constant alone. For a constant sequence the threshold can be zero, as explained below.

A comparison with Alice's level takes $2b$ calls. Start with the true bit for the empty suffix and process the $b$ bit pairs $(X,Y)$ from least significant to most significant. The comparison bit $C$ is replaced by

$$
 C'=C\oplus(X\oplus Y)(C\oplus X).
$$

Equal new bits preserve $C$, and otherwise the answer is $X$. With $C=C_A\oplus C_B$, the two factors have shares $(X,Y)$ and $(C_A\oplus X,C_B)$. Compute same-party products locally and use two PR boxes for the cross products.

For a constant table use threshold **zero**, always giving the shared true bit, and XOR the complementary constant at Bob's end. This encodes the constant case without any enable-bit multiplication. If $K=1$ only the constant case is needed. Once the bit of each slot is shared, Alice takes her share for her chosen slot and the parallel index identity selects Bob's share in 106 further calls. Alice also includes the sign bit of $U$ and restores any reversal. XOR a fresh common fair bit into both final outputs. This makes both marginals fair while keeping the desired parity. Neither party learns the other's setting.

This proves the adaptive budget $214b+106$. The expected cost of this implementation is at most $\delta(214b+106)$, which tends to zero at weak entanglement. The worst-case estimate does not use this small probability.

A product state is local. At maximal entanglement one call suffices by [Cerf et al.](https://arxiv.org/abs/quant-ph/0410027) up to a local basis change. A finite pure-state ensemble chosen by common randomness handles a fixed mixed state using the maximum of its component budgets. For a trivial projector, substitute any local setting and overwrite the local answer by the required constant. The other marginal is unchanged.

## 2. A converse for nested local responses

Write the full behavior as $P=cL+2pR$, with $L$ local and $R$ a normalized nonsignaling law implemented with at most $k$ calls. This fixed-weight decomposition is an assumption on the implementation. We first allow arbitrary $L$.

### 2.1 Why the residual is fair

We need only the real meridian. This property also follows from [Portmann, Branciard and Gisin](https://arxiv.org/abs/1204.2982), Appendix C. For completeness, label a real setting by the plus vector proportional to $(1,t)$, with signed $t\ne0$. Take an infinite chain $t_i=t\lambda^{-i}$ for $i\in\mathbb Z$, alternating parties, starting with either party at zero.

The marginal probability of minus is $p+ct_i^2/(1+t_i^2)$. The amplitude for minus at $i$ and plus at $i+1$ is proportional to $-t_i+\lambda t_{i+1}=0$. Thus the quantum disagreement on each link is exactly the increase in minus probability. Its sum from $-N$ to $N+1$ tends to $c$.

The opposite-party endpoints approach opposite poles, so their disagreement tends to one under $P$, hence also under each component by positive weights. For $L$, use simultaneous local responses (include all local random seeds in the hidden variable). The sum of link disagreements is at least the endpoint disagreement by a union bound. The term $cL$ therefore exhausts the limiting quantum sum. By nonnegativity every fixed link has zero disagreement under $R$. Its minus marginals coincide all along the chain by nonsignaling. Two binary marginals of common minus probability $d$ disagree with probability at most $2\min(d,1-d)$. Taking the endpoints proves $d=1/2$.

### 2.2 A finite triangular test

Use plus vectors proportional to $(1,u e^{i\phi})$ for Alice and $(1,-v e^{i\psi})$ for Bob, with $u,v\ge0$. Direct expansion gives

$$
 P(--)=\frac{u^2 v^2+\lambda^2-2\lambda uv\cos(\phi+\psi)}
 {(1+\lambda^2)(1+u^2)(1+v^2)} . \tag{1}
$$

On the opposite real rays $\phi=\psi=0$, choose $\lambda\le1/64$ and

$$
 m=1+\lfloor\log_2(1/(64\lambda))\rfloor,\qquad
 u_i=8\lambda\,2^i,\qquad v_i=\lambda/u_i,\quad 0\le i<m .
$$

Both radii are in $[8\lambda,1/8]$. Write $\ell_{ij}=cL(--|u_i,v_j)$. The diagonal has a quantum zero, so $R$ disagrees there surely by fairness. For $i<j$, fairness gives

$$
 R(\text{agree}|u_i,v_j)=2R(--|u_i,v_j)
 =\frac{(1-2^{i-j})^2}{(1+u_i^2)(1+v_j^2)}-\frac{\ell_{ij}}p .
$$

Thus disagreement is at most $2\cdot 2^{i-j}+u_i^2+v_j^2+\ell_{ij}/p$, by bounding the deficit of a product of three numbers in $[0,1]$ by the sum of deficits.

### 2.3 Counting message collisions

For this proof only, simulate $R$ by a one-way protocol using shared coins and a message with at most $2^{k+1}$ values. The communication reduction is standard, see [Kaplan et al.](https://arxiv.org/abs/0903.2179) and [Tang, Wang and Bai](https://arxiv.org/abs/2610.32319), Supplement S4.4.

Pad unused boxes with ignored queries. Include both parties' random seeds and $k$ independent fair Alice output bits, indexed by box label, in the shared coins. Alice runs her local algorithm and sends the $k$ inputs by label and her final answer. Bob runs his own algorithm, computing each box output from the public Alice bit and the product of the two inputs to that box. This works for distinct adaptive local orders. For fixed seeds each Alice output string determines all Alice inputs and then Bob's entire string uniquely. Conversely a Bob string determines the inputs on his side and then Alice's string. Exactly these consistent strings have probability $2^{-k}$, the product of the box probabilities. This establishes the simulation without assuming a common order.

For almost every public seed the diagonal disagreements hold simultaneously. Whenever rows $i<j$ send the same message, Alice's final bit is the same and Bob at column $j$ gives the same answer as against row $j$. Consequently the collision probability is bounded by the disagreement probability at $(i,j)$. If the message classes have sizes $n_h$, Cauchy-Schwarz gives at least $(m^2/2^{k+1}-m)/2$ unordered colliding pairs at every seed.

Sum the disagreement bounds. The geometric contribution is $2m-4+2^{2-m}$. The sum of $u_i^2+v_j^2$ over $i<j$ is at most $2(1/8)^2\sum_{d\ge1}d4^{-d}=1/72$, counting from opposite ends. In particular the two contributions sum to at most $2m$. Taking expectations yields

$$
 \frac{m^2}{2^{k+1}}\le 5m+\frac{2}{p}\sum_{i<j}\ell_{ij}. \tag{2}
$$

Call the local responses nested if they admit a common local realization in which Bob's minus events increase with $v$ on this real ray. The diagonal zeros and $v_j<v_i$ then imply $\ell_{ij}=0$ for $i<j$. In fact just these zero coincidences suffice. It follows that

$$
 2^k\ge m/10.
$$

For example $\lambda=2^{-46}$ gives $m=41$, excluding two calls in this class. The local law in Section 1 is nested since Bob's sign is the sign of $z(1-v^2)-2v\omega_x$ with $z>0$ almost surely. This quadratic has exactly one positive root. The adaptive order of growth is therefore sharp in the stated class.

The fair residual argument used access to the full real meridian. For a finite menu alone it suffices to assume fairness at the test settings. Inequality (2) does not imply that a general protocol contains a local branch of the prescribed kind.

## 3. Exactly one PR box on a continuous menu

Here $0<\lambda\le1/1024$. Use the coordinates of (1) with $u,v\in\{0\}\cup[8\lambda,1]$ and arbitrary independent phases. Reversing the measurement and swapping labels covers the reflected directions too. We give a different decomposition $P=cL+2pR$ on this menu.

Put $A=u^2/(1+u^2)$ and $B=v^2/(1+v^2)$. The quantum minus marginals are $p+cA,p+cB$.

### 3.1 A switched use of the PR box

On the branch $R$ of weight $2p$, draw one shared $W$ uniform on $[0,1)$. Alice switches when $W<A$, Bob when $W\ge1-B$. The switches are disjoint since $A+B\le1$. Each side inputs 1 precisely if its setting is nonpolar and it has not switched. Each takes its PR output bit XOR its own switch bit as its minus indicator.

Both marginals are fair. At two nonpolar settings the outputs always disagree. If neither switches the box forces disagreement. If one switches the box gives identical outputs and exactly one is flipped. At $u=0$ Alice never switches and her input is zero, so the agreement probability is $1-B$. At $v=0$ it is $1-A$. Thus the weighted PR contribution to $P(--)$ at $u=0$ is $p(1-B)=p/(1+v^2)$ as required, and similarly on the other axis, including the common pole. Omitting the switch would give a wrong pole probability.

On the local branch take marginals $A,B$, forcing zero local coincidence at either pole. For two nonpolar settings the required local joint probability of minus is

$$
 J=\frac{(uv-\lambda)_+^2+(\lambda-uv)_+^2+
              2\lambda uv(1-\cos(\phi+\psi))}
 {d(1+u^2)(1+v^2)},\qquad d=1-\lambda^2 . \tag{3}
$$

We realize its three terms by nonnegative mixtures of product responses. A mass $m$ with responses $f,g$ in $[0,1]$ spends marginal probabilities $mf,mg$ and produces $mfg$ by independent local coins. Below, compute masses and expenditures **before** dividing by $d$. Every local response vanishes at its own pole, including on components where that convention is implicit. On the nonpolar menu the two marginal budgets before division are $dA,dB$.

### 3.2 The upper square

For $A,B\in[0,1/2]$ define

$$
 F(A,B)=\left(\sqrt{AB}-\lambda\sqrt{(1-A)(1-B)}\right)_+^2 .
$$

This is the first term of (3) before division by $d$. Use threshold pairs $(a_0,b_0)$ in that square with density $\partial_{a_0}\partial_{b_0} F$ and responses $[a_0\le A],[b_0\le B]$. Indeed, putting $x_0=\sqrt{a_0/(1-a_0)}$, $y_0=\sqrt{b_0/(1-b_0)}$, the density vanishes for $x_0y_0<\lambda$ and otherwise, away from equality, equals

$$
 1+\lambda^2-\frac{\lambda(1-x_0^2)(1-y_0^2)}{2x_0y_0}\ge 1/2 .
$$

There is no boundary atom. The first derivatives of the squared positive part vanish on the separating curve, and the active region stays away from the axes for fixed positive $\lambda$. Integrating twice recovers $F$ since its boundary values on the axes are zero. The mass is $F(1/2,1/2)=(1-\lambda)^2/4$. Alice spends

$$
 F(A,1/2)=\frac{(u-\lambda)_+^2}{2(1+u^2)}\le A/2
$$

and Bob satisfies the symmetric formula.

### 3.3 The lower square

Let $r=\sqrt{\lambda}$. Call $u$ small for $8\lambda\le u\le r$, large for $r<u\le1$, and use the same convention for $v$. For all terms in this subsection multiply Alice's response by $1/(1+u^2)$ and Bob's by $1/(1+v^2)$. Each party also tests its own indicated size, returning plus if the test fails.

* For two small radii put $X=u/r,Y=v/r$. Use three product terms of masses $\lambda^2,2\lambda^2,\lambda^2$ with respective factors $((1-X)^2,1)$, $(X(1-X),1-Y)$ and $(X^2,(1-Y)^2)$. The numerator is $\lambda^2(1-XY)^2$.
* For small $u$ and large $v$, use the measure $\lambda^2\,dq/(2q)$ on $r\le q\le1$. The factors are $4(qu/\lambda)(1-qu/\lambda)_+$ and $[q\ge v]$. Both are probabilities. Before the two denominator factors their joint integral is $\int_v^1 2u(\lambda-uq)_+\,dq=(\lambda-uv)_+^2$, using $u\ge8\lambda$. Include the transposed construction as a separate component.
* For two large radii the required contribution is zero.

The combined mass is $4\lambda^2+\lambda^2\log(1/r)$. For small $u$ the marginal expenditure is at most $5\lambda^2/(1+u^2)\le5A/64$, since the mixed-size integral for Alice alone is at most $\int_0^\infty 2u(\lambda-uq)_+\,dq=\lambda^2$. For large $u$ it is at most $\lambda^2\log(1/r)/(2(1+u^2))\le A/64$, using $u^2>\lambda$, $\log(1/r)\le 1/r$ and $r\le1/32$. The same bounds hold on Bob's side.

### 3.4 The angular term and completion

Use mass $\pi\lambda$ and a uniform angle $t$ on a full circle. The response probabilities are

$$
 \frac{2u}{1+u^2}[\cos(\phi-t)]_+,\qquad
 \frac{2v}{1+v^2}\,{\bf1}_{\{\cos(\psi+t)<0\}} .
$$

The average of the positive cosine times the indicator is $(1-\cos(\phi+\psi))/(2\pi)$. To see this, put $x=\phi-t$, reduce the phase sum by reflection to $\gamma\in[0,\pi]$, and integrate $\cos x$ from $-\pi/2$ to $\gamma-\pi/2$. This gives exactly the remaining term of (3) before division by $d$. The means of the two angular factors are $1/\pi$ and $1/2$. Thus the expenditures are at most $\pi\lambda u/(1+u^2)\le(\pi/8)A$ and similarly at most $(\pi/8)B$.

The total expenditure for Alice is at most $(1/2+5/64+\pi/8)A<dA$ at every nonpolar setting, using $\pi<22/7$. The analogous inequality holds for Bob. After division by $d$ the joint components use mass at most

$$
 \frac{1/4+4\lambda^2+\lambda^{3/2}+4\lambda}{d}<1/3 .
$$

Alice's remaining marginal deficit after division is nonnegative and at most

$$
 A-\frac{F(A,1/2)}d \le \frac A2+\frac{\lambda u}{1+u^2}
 \le \frac14+\frac{\lambda}{2}<\frac13.
$$

This also holds at the pole by the zero marginal. Reserve a separate mass $1/3$ for each party. On its own reserve the party returns minus with probability three times its deficit and the other returns plus. Use any remaining mass for two pluses. The marginal deficits depend only on the corresponding local settings. This completes a normalized local simulation, proving (3) and hence the full binary law on the menu.

### 3.5 Necessity of the one call

In a purely local model, the two pole minus events agree almost surely. Denote this common event by $D$, of probability $p$. Choose $u=v=\sqrt{\lambda}$ on the opposite real rays, which are in the menu. Their minus events are disjoint by (1). Yet their intersections with $D$ have probabilities $p/(1+u^2)$ and $p/(1+v^2)$, whose sum exceeds $p$. This contradicts locality.

For small $\lambda$ the menu includes every point of the grid in Section 2. The new local law necessarily allows some $i<j$ coincidences excluded by nesting whenever (2) precludes one call. In particular a test of those settings alone cannot give an unrestricted two-box impossibility proof. The unresolved settings in Section 3 have at least one radius strictly between zero and $8\lambda$ after relabeling. A uniform protocol would have to handle the cross pairs involving those settings with the **same** shared law.
