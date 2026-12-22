# A two-link criterion for the ordinary quantum Zhang–Yeung inequality

**Scope.** This is a sufficient condition and a necessary obstruction to a violation for [PC-10054](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10054). The unrestricted four-party sign remains open here. All registers are finite dimensional. Logs are base two. Discarding a system, or putting an auxiliary system into one of the four letters, is different from conditioning every entropy in the inequality on that auxiliary system.

## 1. A lower bound uniform over extensions

Write the slack as

$$
Z=2I(A:B|C)+I(A:C|B)+I(B:C|A)+I(A:B|D)+I(C:D)-I(A:B).
$$

For a finite-outcome local measurement channel $L$ on $U$, put
$e_L(V)=I(U:V)-I(L(U):V)$, computed before and after the channel. Define the one-way information loss
$d_U(V)=\inf_L e_L(V)$. No restriction to projective measurements is made. Set

$$
d_A^*=\min\{d_A(B),d_A(C)\},\qquad
d_B^*=\min\{d_B(A),d_B(C)\}.
$$

**Theorem.** For every extension of a given $ABC$, including extensions with entangled $D$,

$$
Z\ \ge\ -2(d_A^*+d_B^*).                                      \tag{1}
$$

In fact there is a signed correction. Choose any local measurements $A\to X$ and $B\to Y$. Write $T(U,V,W)=S(U)+S(V)+S(W)-S(UVW)$ and $t=T(A,B,C)-T(X,Y,C)$. Write $a,b$ for any two of the following *original*, separately evaluated losses, one from each line:

* $a=e_{A\to X}(B)$ or $e_{A\to X}(C)$,
* $b=e_{B\to Y}(A)$ or $e_{B\to Y}(C)$.

Then

$$
Z\ \ge\ Z(X,Y,C,D) + t -3(a+b)\ \ge\ t-3(a+b).              \tag{2}
$$

In particular a measurement may preserve just one incident pair per measured party. Those pairs need not coincide. If $AC$ is classical on $A$ and $BC$ classical on $B$, the inequality holds with no compatibility requirement on the two ensembles of C states, no classicality hypothesis on $AB$, $ABC$ or $ABCD$, and no restriction on how $D$ extends the triple. Another case is $AB$ diagonal in a product basis with completely arbitrary tripartite coherences. Small positive losses are also allowed whenever $3(a+b)\le t$.

## 2. The measured endpoint

For classical $X,Y$ write the state as a mixture with conditional states $\rho^{xy}_{CD}$. Extend each block by tensoring the conditional marginal $\rho^{xy}_C$ on a fresh register $R$. This construction uses the specified ensemble, no physical cloning map. It preserves the original state, $XYR$ has the $XYC$ marginal after relabelling, and $I(CD:R|XY)=0$.

Use the five-party inequality attributed to Kaced in Huang, Rippchen and Berta, [Quantum Entropy Prover, Eqs. (35)–(36)](https://arxiv.org/abs/2501.16025) with their $(A,B,C,D,E)=(C,D,X,Y,R)$. For clarity its slack is

$$
I(X:Y|C)+I(X:Y|D)+I(X:Y|R)+I(C:D)+I(X:R|Y)+I(Y:R|X)+3I(CD:R|XY)-I(X:Y).
$$

It equals the following sum of nonnegative terms by the entropy chain rule:

$$
\begin{aligned}
&I(C:D|R)+I(C:R|X)+I(C:R|Y)+I(C:R|DXY)\\
&+ I(D:R|X)+I(D:R|Y)+I(D:R|CXY)\\
&+ I(X:Y|CR)+I(X:Y|DR)+I(X:R|CDY)+I(Y:R|CD).
\end{aligned}
$$

With the extension above it equals $Z(X,Y,C,D)$. Terms involving conditioning on a quantum register use strong subadditivity.

## 3. Lifting through measurements

Expanding entropies gives the identity

$$
Z=4T(A,B,C)-3\left[I(A:B)+I(A:C)+I(B:C)\right]+I(A:B|D)+I(C:D).
$$

During the first channel the loss $t_1$ in total correlation equals $e_{A\to X}(BC)$. Both individual losses $u,v$ against $B,C$ lie in $[0,t_1]$. Indeed, in a Stinespring dilation $A\to XE$, the loss against $V$ is $I(E:V|X)$. This also shows it cannot increase under a local channel on $V$. The conditional mutual information term with D cannot increase under the measurement on A. Thus the old slack minus the new slack is at least

$$
4t_1-3u-3v\ \ge\ t_1-3a.
$$

For the second measurement the loss against $X$ is at most the original loss against $A$, by the same dilation applied to B. Its loss against C is unchanged. Its contribution is therefore at least $t_2-3b$, and $t_1+t_2=t$. This proves (2). For (1), use the sharper stepwise bound $4t_i-3u-3v\ge-2\min(u,v)$, then take infima independently. No minimizer is needed.

**Sharpness of the one-step loss estimate.** Let all four classical registers hold one identical unbiased bit. Measuring A in the complementary basis leaves an independent uniform outcome. The slack increases from 0 to 2, while $t_1=u=v=1$. Thus the factor 2 in that one-step estimate cannot be reduced. This example says nothing about optimality of (1) after optimization. In particular arbitrary dephasing cannot simply be assumed to lower the slack.

## 4. A strict example outside a classical cut argument

In computational order ABCD, let $0<\delta<1$, $p=(1-\delta)/4$, and take diagonal probabilities $p$ on 0000, 0101, 0110 and 1111, and $\delta$ on 1110. Add only the following off-diagonal entries and their adjoints:

$$
\rho_{0000,1111}=p/2,\qquad \rho_{0000,1110}=\sqrt{p\delta}/2.
$$

The nontrivial Schur complement is $p-p/4-p/4=p/2$. The state is genuinely four-party entangled. For any pure vector product across a nontrivial cut, the modulus of the product of the 0000 and 1111 amplitudes equals that for the complementary pair formed by swapping the two strings on that cut. Every decomposition of this density operator uses only its diagonal support. Each such complementary pair outside 0000/1111 contains at least one absent string. Hence no convex combination of vectors product across possibly different cuts can have the displayed 0000/1111 entry.

All pairs are diagonal. Local computational measurements on A and B have $a=b=0$. The $ABC$ coherence survives tracing out D. The only entropy in $Z$ affected by the coherences is $S(ABC)$, which decreases strictly, so $t>0$ and the gain over the measured slack is exactly $4t$. The inequality also follows on an open neighborhood with no exact classicality constraints by continuity of (2) for these fixed measurements.

This example can violate Ingleton. At $\delta=0$ all proper marginals are those for independent fair C,D and $(A,B)=(C\land D,C\lor D)$. Hence $I(A:B|C)+I(A:B|D)+I(C:D)-I(A:B)=-I(A:B)<0$. By continuity the sign persists at small positive $\delta$. The included rational interval check verifies it directly at $\delta=1/64$. Thus the criterion has examples outside the Ingleton region and outside any global classical bipartition, with a coherence that changes an entropy actually used by the question.

## 5. Comparison with local eigenbasis dephasing

The 5 December 2026 entry on the [Agentic Information Theory four-party page](https://www.gokhanmergen.com/agentic-information-theory/problems/quantum-entropy-cone-four-party.html), Claim 3(c), Eq. (5), gives a related lower bound. The entry is labelled unverified. Here is a direct comparison. Its variables $(A,B,C,D)$ correspond to our $(C,D,A,B)$. Let $\Delta$ dephase just our A and B in eigenbases of their own marginal states. In our notation the right-hand side of that bound is

$$
L_{\rm eig}(\rho)=Z(\rho)-Z(\Delta\rho).
$$

Indeed, expanding in entropies gives this difference in terms of the entropy increases on $ABC,ABD,AB,AC,BC,AD,BD$. Single-register increases and the increase on $CD$ vanish. Section 2 gives $Z(\Delta\rho)\ge0$. Thus the earlier bound applies directly to Section 4 and gives $4t$ there. The example in Section 4 alone does not separate the two tests.

**A strict separation on the same four registers.** Take the state $\rho_0$ in Section 4 at $\delta=1/64$, and give each party one additional qubit. The state on the four enlarged registers is $\omega=\rho_0\otimes\sigma$, grouping each original qubit with its additional one. To make $\sigma$, choose a fair bit $K$ and put its classical value in both $C'$ and $D'$. Given $K=i$, prepare $A'$ and $B'$ independently in

$$
|\psi_i\rangle=(k|i\rangle+|1-i\rangle)/\sqrt{k^2+1},
\qquad k=512.
$$

Define $e=1/(k^2+1)$, $s=2k/(k^2+1)$ and $g(v)=h_2((1+v)/2)$, with $h_2$ binary entropy. The single- and double-copy conditional pure states have overlaps $s$ and $s^2$, so their equal mixtures have entropies $g(s)$ and $g(s^2)$. This follows from the two eigenvalues of the Gram matrix of the equally weighted vectors. In $\sigma$, both conditional mutual informations of $A',B'$ given one of the flags vanish, $I(C':D')=1$ and $I(A':C'|B')=I(B':C'|A')=g(s^2)-g(s)$. Consequently

$$
Z(\sigma)=1+3g(s^2)-4g(s),\qquad
\operatorname{Ing}(\sigma)=1+g(s^2)-2g(s).
$$

The additional single-qubit marginal eigenbases are the plus/minus bases. Their outcome laws are independent of $K$ and independent of one another, giving $Z(\Delta\sigma)=1$. The two enlarged measured marginals have simple spectra. For each $r=3p,p$ respectively their four eigenvalues are the pairwise products of $\{r,1-r\}$ and $\{(1+s)/2,(1-s)/2\}$, all distinct for the constants above. Hence the joint eigenbasis measurements are fixed up to phases and permutations. Write $4t_0=Z(\rho_0)-Z(\Delta\rho_0)$. Additivity now yields

$$
L_{\rm eig}(\omega)=4t_0+Z(\sigma)-1 < -0.96.
$$

For (2), instead measure each of the enlarged A and B in the computational product basis. Choose the original pair losses against the enlarged C on both sides. On $\rho_0$ these vanish. On $\sigma$ each outcome has binary error $e$ against $K$, giving loss $g(s)-1+h_2(e)$. The total correlation loss on $\sigma$ is nonnegative by data processing, so

$$
Z(\omega)\ \ge\ t-3(a+b)\ \ge\
t_0-6\big[g(s)-1+h_2(e)\big]>0.0047.
$$

The [interval check](check.py) certifies both strict numerical comparisons, $0<a=b<0.0001$, and $\operatorname{Ing}(\omega)<-0.09$. In fact the lower bound from (2) works for every extension of this enlarged three-party marginal. The displayed state is genuinely four-party entangled, since discarding the primed registers locally recovers $\rho_0$ and preserves biseparability if present. Hence a hypothesis imposing classicality on an entire bipartition cannot hold.

The comparison concerns the **displayed** eigenbasis bound evaluated directly on the four given registers. Keeping the entire measured slack in the entropy identity recovers $Z$ itself. Other bases, alternative arguments, or treating known product factors separately can also help. The strict signs persist in an open neighborhood, since the eigenprojectors are continuous at simple spectra and all other channels used here are fixed. The neighborhood contains full-rank states without the product decomposition. No claim of optimality of (2) is made.

## 6. Limitations

The five-party linear certificate and the classical conditioning construction have antecedents cited above. The quantitative conclusions here concern losses on separately chosen pair marginals for general local measurement channels. [Fanizza, §3](https://arxiv.org/abs/2612.06097) treats a fifth conditioning system. The unconditioned four-party inequality is a separate question. If both measured parties lose redundant information on their incident links, the correction in (2) can be negative. This work neither establishes the unrestricted sign nor gives an unconditional violation.
