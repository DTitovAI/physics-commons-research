# Compactness and rigidity for the unregularized bosonic loss channel

## 1. Scope

Let $L=\mathcal E_\eta^{\otimes n}$, $0<\eta<1$, $1<p<q<\infty$, $n$ finite and positive. Write $C=\|L\|_{S_p\to S_q}$. The [PC-90644 question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090644/) asks for the value of $C$. That value is already claimed in the following preprints.

* [F] Yi Yu, [Theorems F, F* and H, v2](https://doi.org/10.5281/zenodo.25165555), and [P] Yi Yu, [Sharp Schatten norms, v8](https://doi.org/10.5281/zenodo.25518483), Theorem 1. See also [Yu, Theorem M](https://doi.org/10.5281/zenodo.25165560). The question left in [P] after Theorem 21 and under Open questions concerns the actual optimizers when regularization is removed.
* [G] Yi Yu, [Induced Schatten Norms and Maximisers of Bosonic Gaussian Channels](https://doi.org/10.5281/zenodo.25509995), Theorem B, already includes equality when $p'$ and $q$ are integers at least two in the strict range. The gain of pure loss is injective and its noise matrix is positive definite. The extension here uses real orders and also concerns near-maximizers.
* [L] Yonglong Li, [The Sharp Quantum Young Inequality for Bosonic Convolution](https://arxiv.org/abs/2612.28990), Theorem 1, gives another route to the value, assuming that preprint theorem. Set the environment order to one, its state to vacuum, and the output order to $q$. The strict margin is $1/p-1/q>0$. In the thermal supremum increasing the environment mean increases the output mean without changing the environmental trace norm. Thus its optimum is vacuum. This specializes [L] to the displayed formula of the question. The equality and compactness analysis of [L, §4, Theorem 3] uses additional strictly positive output noise and interior input orders. The environment here is fixed to vacuum and there is no additional noise. Section 3 below shares the concentration and splitting strategy of [L, §4], with different estimates for this setting.

**Results here.** Without using the sharp value or any of the preprint inequalities, I prove the following.

1. Every normalized maximizing sequence, even of complex operators, has a subsequence converging strongly in $S_p$ after suitable phase-space displacements. In particular a maximizer exists.
2. Every positive maximizer and its output are faithful with rapidly decreasing number tails, as are their positive powers. Every complex maximizer is positive up to a constant phase.

I then use the **strict weight comparisons** of [F, P] to prove the following stronger conclusion for the physical channel. This part depends on those comparisons. For $q\ge3/2$ the required inputs are analytic. For $q<3/2$ the general route in [P] uses interval certificates for amplification, which I have **not** independently verified. Sections 2–5 below do not depend on them.

3. Given the cited comparisons, all unit $S_p$ maximizers are
$$
 e^{i\phi}D(z) X_* D(z)^*,\qquad
 X_*=(1-x^p)^{n/p}x^N ,
$$
where $N$ is total number, $D$ is a Weyl displacement and $x$ is the thermal root in Section 6. Every unit maximizing sequence has $S_p$ distance tending to zero from this orbit. This gives qualitative stability, without a claimed rate.

The same conclusions for the dual amplifier follow as specified below. The proof uses the actual maximizing equations. Uniqueness of maximizers for a sequence of regularized problems alone does not imply uniqueness at its limit.

## 2. Number cutoffs for the channel and its adjoint

Use multi-index number kets. The Kraus operators are
$$
 K_m|j\rangle=\binom{j}{m}^{1/2}(1-\eta)^{|m|/2}
       \eta^{(|j|-|m|)/2}|j-m\rangle
$$
when $m\le j$, and zero otherwise. Thus $L(B)=\sum_m K_m B K_m^*$, $L^*(B)=\sum_m K_m^* B K_m$, $L(I)=\eta^{-n}I$ and $L^*(I)=I$. By trace duality and interpolation both maps are bounded on each Schatten class. They also act normally on bounded operators. $L^*$ equals $\eta^{-n}$ times the channel of quantum-limited amplification with gain $1/\eta$ per mode, directly by the number-basis expansion. Let $P_R=1_{N\ge R}$ and $F_R=I-P_R$.

For $T=L,L^*$ there are fixed $0<d<1$, $c>0$, $A<\infty$ such that for all bounded $B$ and $R\ge1$,
$$
\begin{split}
 \|P_R T(B) F_{dR}\|_\infty &\le A e^{-cR}\|B\|_\infty,\\
 \|P_R T(B)\|_\infty &\le A\|P_{dR}B\|_\infty+A e^{-cR}\|B\|_\infty. \tag{1}
\end{split}
$$
Here is a proof that includes coherences. Write $T(B)=V^*(B\otimes I)V$, with the components of $V$ equal to $K_m^*$ for loss and $K_m$ for the adjoint. In $V|j\rangle$, with $l=|j|$, the squared amplitudes of the label $k=|m|$, normalized by $\|V\|^2$, have the laws
$$
 \binom{l+n+k-1}k\eta^{l+n}(1-\eta)^k
 \quad\text{and}\quad
 \binom lk(1-\eta)^k\eta^{l-k}
$$
respectively. These follow by multiplying the one-mode generating functions. The second is a sum of $l$ Bernoulli variables and the first a sum of $l+n$ geometric variables on $\mathbb N_0$. Projections on label sets or on the first register's number leave images of distinct number kets mutually orthogonal.

For either law take a label threshold $\delta R$ with $\delta$ half the single-summand mean. The lower tail for $l\ge R$ and upper tail for $l<dR$ are exponentially small uniformly for sufficiently small $d$. For example, with summand moment generating function $M$ and small fixed $u>0$, $u\delta+\log M(-u)<0$ and $-u\delta+d\log M(u)<0$. The fixed extra $n$ gives a bounded multiplier. Split the environment label at this threshold. On either side one of $VP_R,VF_{dR}$ has exponentially small restricted norm, giving the first inequality. The norm of a restricted column operator is governed by the largest such probability to the power one half, since distinct input kets are still orthogonal after restriction. For the second, the first register of $VP_R$ has number at least $R$ for loss. For the adjoint it is a binomial survivor count with parameter $\eta$, below $dR$ with exponentially small probability if $d<\eta/2$. Insert the first-register cutoff on the left of $B$. Taking square roots only changes $c$.

## 3. Existence and compactness modulo displacements

**Detecting concentration.** For any bounded sequence $B_j$ in operator norm,
$$
 \sup_z|\langle z|B_j|z\rangle|\longrightarrow0
 \quad\Longrightarrow\quad
 \|L(B_j)\|_\infty\longrightarrow0, \tag{2}
$$
where $|z\rangle$ denotes a coherent state. To see this, mix with a trace-class environment $T$ by the same beam splitter instead of vacuum and write the output as $L_T(B)$. For $T\ge0$, $L_T(I)=\eta^{-n}\operatorname{Tr}(T)I$. Indeed, covariance implies scalarity by Weyl irreducibility. More directly, resolve the identity as $\int |z\rangle\langle z|\,d^{2n}z/\pi^n$ on the input. The outputs are displacements by $\sqrt\eta z$ of the vacuum-input output of trace $\operatorname{Tr}(T)$. Integration gives the formula by Weyl orthogonality, first as positive quadratic forms. This construction extends to bounded inputs by positive monotone limits. Thus for self-adjoint $T$,
$\|L_T\|_{\infty\to\infty}\le\eta^{-n}\|T\|_1$ by positive decomposition.

For a product thermal environment of common mean $m=\eta/(1-\eta)$ the output equals
$$
 \int \langle z|B|z\rangle\,|\sqrt\eta z\rangle\langle\sqrt\eta z|\,d^{2n}z/\pi^n .
$$
Indeed on coherent inputs the Gaussian density $e^{-|z-w|^2}$ gives a displaced thermal output of mean $\eta$ per mode, exactly the environment contribution $(1-\eta)m$. Equality on coherent projectors determines the maps by expanding the input projector times $e^{|w|^2}$ in number kets and using normality. For larger means add independent Gaussian displacement noise. Hence the operator norm is at most $\eta^{-n}\sup_z|\langle z|B|z\rangle|$, also for complex $B$ by Cauchy-Schwarz.

The vacuum projector is in the trace-norm closure of the real span of these thermal environments. In fact, a bounded functional annihilating $(1-t)^n t^N$ for $\eta<t<1$ gives a power series in $t$ with coefficients bounded by a constant times the polynomial shell dimensions. Vanishing on the interval forces its constant coefficient to vanish. Use separation in the real self-adjoint trace class. Approximate the vacuum to fixed tolerance, then take $j\to\infty$, then let the tolerance tend to zero. This proves (2).

**Splitting.** Let $\|B_j\|_p=1$ and $\|L B_j\|_q\to C>0$. Since $\|L B_j\|_q^q\le\|L B_j\|_\infty^{q-p}\|L B_j\|_p^p$, (2) provides coherent diagonal entries bounded away from zero along a subsequence. Conjugate by displacements moving those inputs to the origin. This preserves both norms by covariance. Use reflexivity to extract a weak limit $B$ in $S_p$. The vacuum entry gives $B\ne0$. Write $R_j=B_j-B$.

For fixed $M$,
$$
 \|L(F_M R_j)\|_q+\|L(R_j F_M)\|_q\longrightarrow0,\qquad
 \|F_M L(R_j)\|_q+\|L(R_j) F_M\|_q\longrightarrow0. \tag{3}
$$
For the first pair, $L(F_M R_j)$ has rows confined to $F_M$ because loss lowers number. Its bounded finite corners go to zero by weak convergence. The remaining high columns are uniformly small in operator norm by (1) applied to the adjoint **input** $R_j^*F_M$ with a large cutoff. Finite row rank converts this to $S_q$. The other term follows by adjoints. The second pair follows by exactly the same finite-row estimate after projecting on the output.

Consequently
$$
 C^q=\|LB\|_q^q+\lim_j\|LR_j\|_q^q .
$$
Indeed approximate $LB$ by $F_M LB F_M$ in $S_q$ and use (3) to replace $LR_j$ by $P_M LR_j P_M$ at fixed $M$. Orthogonal blocks add in the $q$-th power. The error in powers is uniformly controlled by the norm error on bounded sets, giving the equality by upper and lower limits. On input, two-block pinching gives
$$
 \limsup_j\|P_M B_j P_M\|_p^p\le 1-\|F_M B F_M\|_p^p.
$$
By (3) we may replace $LR_j$ by $L(P_M R_j P_M)$ in the limit at fixed $M$. Apply the norm bound, then let $M$ grow using $\|P_M B P_M\|_p\to0$. With $u=\|B\|_p^p$ we obtain
$$
 1\le u^{q/p}+(1-u)^{q/p}.
$$
Since $0<u\le1$ and $p<q$, $u=1$. Weak convergence plus convergence of norms in uniformly convex $S_p$ gives strong convergence. This proves assertion 1.

## 4. Faithfulness and automatic regularity

For a positive maximizer $X$ of unit norm, set $Y=LX$ and $\mu=\|Y\|_q^q$. By the equality condition for Schatten duality,
$$
 L^*(Y^{q-1})=\mu X^{p-1}. \tag{4}
$$
The supports of $Y$ and $X$ are respectively the closed spans of $K_m\operatorname{supp} X$ and $K_m^*\operatorname{supp}Y$, by the positive Kraus sums and (4). Here the support denotes a subspace. Hence $\operatorname{supp}X$ reduces every $K_m^*K_l$. This family has scalar commutant. Indeed $K_0^*K_0=\eta^N$ isolates the vacuum line and $K_m^*K_0$ applied to the vacuum gives a nonzero multiple of each number ket. A commuting operator is fixed everywhere by its vacuum scalar. Thus $X$ is faithful, and so is $Y$ by the dense range of $K_0$.

Write $b_B(R)=\|P_R B\|_\infty$. If $A\ge0$ is a bounded output of either map in (1), for any fixed $h>0$ there exist $d_h,c_h>0$ with
$$
 b_{A^h}(R)\le b_A(d_hR)^h+O_A(e^{-c_hR}). \tag{5}
$$
Take an integer $k\ge h$. In $P_R A^k$ insert successive cutoffs $P_{dR},\ldots,P_{d^{k-1}R}$ between factors. The first failed cut at each stage has exponentially small norm by (1). The surviving product is bounded by $b_A(d^{k-1}R)^k$. For real $h$, on each unit vector $v$ in the high subspace the scalar spectral moment inequality gives $\|A^h v\|\le\|A^k v\|^{h/k}$. Take the supremum, use self-adjointness and subadditivity of the power $h/k$. This proves (5), including for fractional powers.

Apply (5) to $Y$ with exponent $q-1$ and to $X^{p-1}$ with exponent $1/(p-1)$. Between these steps use the second inequality of (1) and (4). For some fixed $0<d_0<1$, $a,c>0$ this yields
$$
 b_X(R)\le a b_X(d_0 R)^\gamma+a e^{-cR},\qquad
 \gamma=(q-1)/(p-1)>1. \tag{6}
$$
All constants may depend on the maximizer. Since $X$ is compact, $b_X(R)\to0$. For any $M>0$ take $R_0$ large enough that $a b_X(d_0R)^{\gamma-1}\le d_0^M/2$ above $R_0$. Then $R^M b_X(R)$ is bounded by half its value at $d_0R$ plus a bounded remainder, proving rapid decay. Equations (1) and (5) now give it for $Y$ and for **all** positive powers of $Y$ and $X$ (for $X$ use powers of $X^{p-1}$).

For clarity, the dimension of shell $l$ is $\binom{l+n-1}{n-1}$. Row norm decay and its column counterpart therefore imply trace-class bounds after arbitrary fixed polynomial weights on either or both sides, by summing matrix entries against the polynomial multiplicities. For two-sided weights use the geometric mean of the two separate bounds. This justifies all number-basis limits and products with creation or annihilation operators below.

These conclusions apply to positive amplifier maximizers too. For the amplifier proportional to $L^*$, a positive maximizer gives by norming duality a positive maximizer of $L$ at the dual exponents, and the original input is proportional to a positive power of its loss output. The amplifier output is proportional to a power of the dual input. This uses (4) with the roles reversed and no sharp norm assertion.

## 5. Equality for nonpositive operators

Let $B=U X$ be polar, $\|B\|_p=1$, $\|L B\|_q=C$, and $A=|B^*|=U X U^*$. Write $LB=V|LB|$, $D=|LB|^{q-1}/C^{q-1}$. Using Hilbert-Schmidt Cauchy-Schwarz on the two Kraus families $D^{1/2}V^*K_m U X^{1/2}$ and $D^{1/2}K_m X^{1/2}$ gives
$$
 C=\operatorname{Tr} D V^* L B
 \le(\operatorname{Tr} V D V^* L A)^{1/2}
       (\operatorname{Tr} D L X)^{1/2}\le C.
$$
The positive square sums are finite by Hölder. Both $X,A$ maximize, so are faithful, making $U$ unitary. Equality in the two Hölder bounds makes $D$ and $V D V^*$ the faithful norming functionals of $LX,LA$. Hence $V$ is unitary too. Both families have squared norm $C$ and their inner product equals $C$, so they agree. Injectivity of $D^{1/2}$ and density of the range of $X^{1/2}$ imply $K_m U=V K_m$ for every $m$. Thus $U$ commutes with every $K_m^*K_l$ and is scalar by Section 4. The same argument for the amplifier uses the family $K_m K_l^*$, containing $\eta^N$ and $K_0 K_l^*$ which generate all kets from vacuum. In particular assertion 1 supplies a positive maximizer with all the properties in Section 4.

## 6. From strict comparison to the full equality statement

Here we specify precisely what is imported. We use [F, §§1–4, 8–10] and [P, §§2–5, 9, 13 and the proof of Theorem 1] for their structural inequalities and scalar comparisons. We do **not** assume that the optimizer of a regularized map converges to an arbitrary optimizer of the physical map. We show why the hypotheses needed for the strict quadratic-form argument hold on the latter.

Consider a leg $T$ consisting of $n$ identical pure-loss channels or identical quantum-limited amplifiers at orders $2\le r<s<\infty$. For brevity use $X,Y=TX,\mu=\operatorname{Tr}Y^s$ on this leg, $\operatorname{Tr}X^r=1$. Center a positive maximizer by a displacement so that $\operatorname{Tr}X^r a_j=0$ for each annihilator $a_j$, possible by Section 4 and $D(z)^*a_j D(z)=a_j+z_j$. Displacement covariance preserves the ratio, so Section 4 applies again to the centered optimizer.

Write $x,v$ for the thermal root and its output parameter. For loss they obey
$$
 v=\frac{\eta x}{1-(1-\eta)x},\qquad
 x^{r-1}=1-\eta+\eta v^{s-1}.
$$
For amplification of gain $g>1$ the equations are $v=1-(1-x)/g$, $x^{r-1}=v^{s-1}/[g-(g-1)v^{s-1}]$. Only interior roots are used. Existence and uniqueness follow from [F, Lemma 15 and §9.1] or [P, Lemmas 9, 27].

For a positive faithful compact $Z$ with eigenvalues $z_i$ and eigenvectors $e_i$ write
$$
 Q_{t,y}^Z(H)=\sum_{i,k}\operatorname{dd}_{t-1}(yz_i,z_k)
       |\langle e_i,H e_k\rangle|^2,\qquad
 \operatorname{dd}_a(u,w)=\frac{u^a-w^a}{u-w}
$$
with the derivative on the diagonal. A **strict comparison** on this leg means that for some $\Lambda<c c_*$, every centered Hilbert-Schmidt $H$ ($\operatorname{Tr}X^{r-1}H=0$) satisfies
$$
 Q_{s,v}^Y(T H)\le\Lambda\mu Q_{r,x}^X(H),\qquad
 (c,c_*)=
 \begin{cases}
 ((1-(1-\eta)x)/\sqrt\eta,1/\sqrt\eta)&\text{loss},\\
 (\sqrt g,(g-(g-1)v^{s-1})/\sqrt g)&\text{amplifier}.
 \end{cases} \tag{7}
$$

**Why the cited comparisons apply.** In [P, Definition 13 and Lemmas 14–17] the hypotheses on the maximizing problem are exactly the standing assumptions before Definition 13: bounded 2-positive, Hermiticity preserving $S_r\to S_s$, $2\le r<s$, and faithful input and output at a normalized positive maximum. These were proved above. For the structural pair notation there, $W(t)=t\kappa_r(xt)$ with $\kappa_r(z)=(1-z^{r-1})/(1-z)$ gives exactly our input form after multiplication by $\mu$, since $z_k^{r-1} z_i^{-1} W(z_i/z_k)=\operatorname{dd}_{r-1}(xz_i,z_k)$. The output convention omits $\mu$. Thus an input weight at most this $W$, and an output weight dominating the analogous weight divided by $\Lambda$, imply (7). The input weight is bounded by the Hessian weight, permitting Lemma 17. The threshold in [P, Theorem 21] is $\kappa_s(v)/\kappa_r(x)=c c_*$ by the root equations. The strict hypothesis at the physical root suffices. No strict noise assumption occurs in these structural lemmas.

Here is the range of the imported scalar inputs.

* For $2\le r\le3$ either channel uses [F, proof of Theorem F, §8], which constructs the pair and a multiplier strictly below the threshold, including boundary channels. At $r=2$ take the Hessian pair and $\Lambda=1$.
* For loss at $r>3$, [P, Proposition 18, Lemmas 22–23 and §9] gives the required pair with any multiplier strictly between $1$ and $x/v$. 
* For amplification at $r>3$ use the finite subdivision of [P, Lemma 32, proofs of Theorems 5, 90 and 1, Corollary 55 and Proposition 85]. The input needed is that its component legs satisfy the hypothesis of [P, Theorem 21], hence (7), with matched intermediate thermal parameters. The proof routes use [P, Lemma 30] or the direct comparison on the corresponding subinterval. Here we rely on the cited certificate-dependent inequalities as stated, without claiming an independent interval verification. The argument below also proves a conditional statement for any subdivision with these properties.

**Physical equality.** Fix $a=a_j$ and let $\Delta=aX-xXa$, $\Delta'=aY-vYa$, $\theta=v^{s-1}$. The ladder relations [F, Lemma 2.1, (2.3)] give
$$
 T\Delta=c\Delta',\qquad
 T^*(aY^{s-1}-\theta Y^{s-1}a)
     =c_*\mu(aX^{r-1}-x^{r-1}X^{r-1}a).
$$
The second equality uses the Euler equation. These relations apply by the number estimates of Section 4. In particular $\Delta$ is Hilbert-Schmidt and centered by cyclicity. Pair the second equality with $\Delta$ in Hilbert-Schmidt inner product and use the first equality. Entrywise in each eigenbasis, $aX^{r-1}-x^{r-1}X^{r-1}a$ has entries those of $\Delta$ times $\operatorname{dd}_{r-1}(xz_i,z_k)$ with $z_i$ the eigenvalues of $X$, and likewise for $Y$. All eigenvectors lie in the ladder domains by Section 4. This gives
$$
 Q_{s,v}^Y(T\Delta)=cc_*\mu Q_{r,x}^X(\Delta).
$$
By (7) and strict positivity of every divided difference, $\Delta=0$. This is the algebra of [F, §§4.3–4.7] applied directly at the physical optimizer. For all $j$ one now has $a_j X=x X a_j$. In number coordinates the recurrence is
$\sqrt{k_j+1}X_{k+e_j,l}=x\sqrt{l_j}X_{k,l-e_j}$, with right side zero at $l_j=0$. It kills entries with first index larger in any coordinate. Hermiticity kills the rest off diagonal. The diagonal is $X_{0,0}x^{|k|}$. Undo centering to obtain precisely the displacement orbit.

## 7. Assembly and stability

In particular the physical optimizers on a single strict leg are the thermal orbit. This also gives attainment by the centered thermal input because Section 3 (or duality) supplies a maximizer. On a subdivision into matched legs the norm upper bounds telescope, and the thermal input attains their product. Indeed its output on each leg is a scalar times the next thermal maximizer. Any maximizer of the composite must saturate **every** intervening norm inequality, in particular the first. Thus the preceding proof covers subdivided amplification as well.

For $1<p<q\le2$ apply the result to $L^*$ at $2\le q'<p'$ using Schatten duality. If $X$ is positive optimal, $(LX)^{q-1}/C^{q-1}$ is dual optimal and hence a displaced thermal product. Equation (4), displacement covariance of the dual channel, and the fact that a positive power of a thermal product is a scalar times another thermal product give the asserted form of $X$. The dual root correspondence is [F, §9.1]. For $p<2<q$ split pure loss at order two with matched thermal roots as in [F, Lemma 12]. Explicitly if $x,v$ solve the displayed loss equations at $p,q$, then $h_p(x)=h_q(v)$ where $h_t(y)=y(1-y^{t-1})/(1-y)$. Set $m=h_p(x)=h_q(v)$, so $v<m<x$. Use two transmissivities $[m/(1-m)]/[x/(1-x)]$ and $[v/(1-v)]/[m/(1-m)]$. Their product is $\eta$, and $h_2(m)=m$ verifies matching. The first leg uses only amplification starting at two in the dual argument. This finishes the stated range distinction. Amplifier equality for any remaining orders follows by the same duality from loss, and compactness of maximizing sequences for the amplifier follows by duality as well: norm the outputs of a unit maximizing sequence by unit dual vectors, which maximize asymptotically for the adjoint. Displace both according to covariance and take a strongly convergent dual subsequence. Its adjoint images converge in the dual input class to a vector of norm equal to the channel norm. Pairing with the primal inputs tends to this norm. Uniform convexity forces their convergence to the unique unit norming vector. 

For a thermal state of mean $E=x/(1-x)$ the output mean is $\eta E$. Evaluating on the product gives
$$
 C=\left(\sup_{E\ge0}
 \frac{((E+1)^p-E^p)^{1/p}}{((\eta E+1)^q-(\eta E)^q)^{1/q}}\right)^n .
$$
This value belongs to the earlier work described in Section 1. Here the additional equality information applies to **all** operators in $S_p$, including correlated non-Gaussian inputs. Finally, if unit near-maximizers stayed a fixed positive distance from the stated orbit, assertion 1 would give a translated subsequence converging to a unit maximizer at the same positive distance, contradicting the classification. Even without any of the comparisons of Section 6, assertion 1 gives convergence in distance to the set of actual unit maximizers by exactly the same argument.

No conclusion is claimed for $p=q$, for a mode with unit transmissivity, or about the rate of approach to the orbit.
