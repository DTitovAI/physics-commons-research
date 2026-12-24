# 4. Error versus degree, and examples

This note uses the notation of the [finite certificate](2-filter.md). All estimates on measurement counts in this section concern exact data.

## Dimension-free degree estimate

At a given regulator assume $p_0\ge c>0$, $x_i-x_0\ge\Delta>0$ for $i>0$, and $E e^{\eta X}\le K$ for some $\eta>0$. For example, $p_i/p_0\le1-\gamma$ implies a separation at least $c\gamma$ since
$$
 x_i-x_0=p_0^\tau(1-(p_i/p_0)^\tau)/\tau\ \ge\ p_0^\tau(1-p_i/p_0)
$$
by concavity. In the replica case take $\eta=1,K=e$. Write $z_n$ for the least compressed eigenvalue of degree $n\ge1$. Put
$$
 R=64n/\eta+2\Delta,\qquad
 \epsilon_n=\frac{4R e^{-4n\sqrt{\Delta/R}}+K R e^{-\eta R}8^{2n}}{c}.
$$
Then
$$
 0\le z_n-x_0\le\epsilon_n,\qquad
 0\le p_0-q_\tau(z_n)\le\epsilon_n,\qquad
 p_0\le V_n\le(\sqrt{p_0}+\sqrt{\epsilon_n/\Delta})^2 . \tag{9}
$$
In particular if $\epsilon_n<c$, the coefficient of $C$ in (3) is at most
$$
 \frac{\epsilon_n+2\sqrt{\epsilon_n/\Delta}+\epsilon_n/\Delta}
 {c(c-\epsilon_n)}.
$$
This gives root-exponential convergence with constants independent of the number of degrees of freedom when the hypotheses are uniform. It does not estimate the cost of measuring the necessary high differences.

To prove (9), test the Rayleigh quotient on
$$
 H(y)=T_n((R+\Delta-2y)/(R-\Delta))\,/\,T_n((R+\Delta)/(R-\Delta)),\qquad y=X-x_0 ,
$$
where $T_n(\cos t)=\cos(nt)$. Then $H(0)=1$ and the denominator is at least $\exp(2n\sqrt{\Delta/R})/2$, by the hyperbolic cosine formula and $\operatorname{arcosh}((1+t)/(1-t))=2\operatorname{artanh}\sqrt{t}$. The part of $E(y H^2)$ on $[\Delta,R]$ is at most the first numerator term. For $y>R$ use $|H|\le(8y/R)^n$ from $R\ge2\Delta$ and $|T_n(u)|\le(2|u|)^n$ for $|u|\ge1$. The function $y^{2n+1} e^{-\eta y}$ decreases for $y\ge R$. Thus the tail is at most the second term. Divide by $E H^2\ge c$. Since $|q_\tau'|\le1$, the second assertion follows. Finally $E P_n^2=E P_n=V_n$ and $E[P_n^2\mathbf1_{i>0}]\le V_n\epsilon_n/\Delta$ give $V_n\le\sqrt{p_0 V_n}+\sqrt{V_n\epsilon_n/\Delta}$ by Cauchy-Schwarz.

For a fixed regulator even a countable transfer spectrum has a positive separation from a simple top and $X\le1/\tau$. Consequently the degree can always be increased until the measured bound in (3) is as small as prescribed, assuming exact input. The parameters used to prove termination need not be known to the procedure. For instance, computing a center with radius at most $1/N$ at each mesh gives an equivalent sequence for the literal inner limits, with no a priori bound on periods. The limiting moment result of section 3 instead uses only fixed orders at each fixed volume.

## A replica option using three trace ratios and one extra signal

For $h=M$, put $q=R_{j+1}/R_j$ for $j\ge1$. This is a weighted mean of the probabilities, hence $q\le p_0$. Use $P=(1-X)^j/q^j$, $V=R_{2j}/q^{2j}$, $W=U_j/q^j$ in (3). The norm proof requires only $p_0\ge q$ and $P(x_0)\ge1$. As $j$ grows, $q\to p_*$, $V\to d p_*$ and $W/V\to f_*$ on the replica profile of section 3. Indeed $R_j/p_*^j$ differs from $d p_*$ by at most $\theta^j$ with some $\theta<1$, by isolation of the top. Thus $(q/p_*)^j\to1$. This variant uses the base reading and variance, unmarked ratios at $j,j+1,2j$, and one extra marked reading. It is a special case of power filtering. The shift by one lattice step and its high precision requirement are both avoided at the cost of longer cylinders.

## A two-ratio isolation test without full moment convergence

This variant uses only replicas. It gives a finite **unmarked** diagnostic at each fixed $k$. Write $R_j=\sum p_i^{j+1}$ and choose an integer $j\ge1$. Set
$$
 Q_j=R_{j+1}/R_j,\qquad D_j=R_j/Q_j^{j+1}-1 .
$$
On any family with a simple top, the following two conditions are equivalent, with constants allowed to change.

* $p_0\ge c>0$ and $p_1/p_0\le\theta<1$ uniformly, setting $p_1=0$ in rank one.
* For one fixed $j$, $Q_j\ge c'>0$ and $D_j\le b<1$ uniformly.

In the second condition $p_0\ge Q_j$ since the ratio is a weighted mean, and
$$
 (p_1/p_0)^{j+1}\le R_j/p_0^{j+1}-1\le D_j .
$$
Conversely write $R_j=p_0^{j+1}(1+e_j)$, where $e_j\le\theta^j/c$. Then $Q_j\ge p_0/(1+e_j)$ and $1+D_j\le(1+\theta^j/c)^{j+2}\to1$. This proves the equivalence. The two ratios are two normalized partition functions at $(j+1)M$ and $(j+2)M$, with a common base $Z_M$. They are independent of the test word. No single predefined $j$ is guaranteed to work. For just a single regulator the inequalities hold with its own constants.

Now suppose the second condition holds on a mesh tail at fixed $k$. Take $c=c'$, $\theta=b^{1/(j+1)}$. For every extra replica count $l\ge1$,
$$
 |m^{[l]}-d_0|
 =\left|\frac{\sum_{i>0}p_i(p_i/p_0)^l(b_i-b_0)}
 {\sum_i p_i(p_i/p_0)^l}\right|
 \le \frac{\sqrt C}{c}(1+c^{-1/2})\,\theta^l. \tag{10}
$$
Indeed $\sum p_i|b_i|\le\sqrt C$ and $|b_0|\le\sqrt{C/c}$. This compares the **unchanged** insertion on a longer cylinder with the ground value at the original regulator.

Assume bounded $C$ at fixed $k$ and mesh limits of the base reading and the readings at any unbounded sequence of replica counts $l_s$. Then (10) gives the Cauchy property of the actual $d_{0,k,N}$ in $N$, by choosing a large fixed $l_s$ first and then refining. Its inner limit equals $\lim_s\lim_N m^{[l_s]}_{k,N}$. This does not require convergence of any other marked moments, or even convergence of the two unmarked ratios. Consequently E8 for this test is equivalent to
$$
 \lim_{k\to\infty}\lim_{s\to\infty}\lim_{N\to\infty}
 (m^{[l_s]}_{k,N}-m_{k,N})=0 .
$$
The constants and the sequence can depend on $k$. Alternatively choose one count at each $k$ so that the certified upper bound in (10), using a uniform upper bound on $C$ on the mesh tail at that fixed volume, is at most $1/k$. Then it suffices and is necessary that the inner difference for **those** counts vanish with $k$. The unbounded sequence hypothesis still supplies existence of the literal inner limit. This finite diagnostic concerns spectral isolation. It alone does not prove convergence of any inserted measurements or of the final difference.

## Two tests of scope

1. Set the three probabilities to $(2/5,7/20,1/4)$, take $S_{ii}=p_i^{1/M}$ and a diagonal signal $(0,5,-7)$ at $r=0$. Then $m=d_0=0$, while $C=21$ at every separation. The ground probability is below one half. The unmarked bound alone stays positive. Degree two in (3) proves exact agreement. For the square of this signal the disagreement is $-21$. Thus success for a list of elementary probes does not justify success for the generated algebra of words.
2. Tensor a two-level active transfer $\operatorname{diag}(1,e^{-a})$ with that three-state system. Take $a=L_k/M$ and words on the active factor only, built from a fixed finite set of bounded matrices with fixed nonnegative physical time gaps approximated by lattice steps. In raw units the spectator part of a slab is its empty transfer. All spectator factors cancel from the periodic and ground readings, while the largest total probability is $(2/5)/(1+e^{-L_k})$. Assume $L_k>1$. The six probabilities at fixed $k$ are independent of the mesh and have a simple top. For a fixed word supported within length $s$, the active diagonal entry on the excited level, divided by the empty transfer there, is bounded by $e^{s+o(1)}$ times the product of the matrix norms. Hence the error is at most $(1+e^{s+o(1)})e^{-L_k}$ times that product. The marked and unmarked moments have mesh limits for either stride, and the separated bounds are finite at fixed $k$. This gives simultaneous agreement for every fixed word of this restricted algebra despite nonvanishing excited probability. The spectator is invisible by assumption. No such factorization is assumed for the theorem or asserted on the selected Wilson family.

[Proof overview](proof.md)
