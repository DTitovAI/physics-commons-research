# Maximal resistance to background noise with extensible causality and two binary outputs

## Statement

Take trivial global past and future. Each lab has one input qubit and one output qubit. In the order $A_I B_I A_O B_O$ define on the input pair

$$
 P=|00\rangle\langle00|+|11\rangle\langle11|,\quad
 H=|00\rangle\langle11|+|11\rangle\langle00|,\quad
 K=-i|00\rangle\langle11|+i|11\rangle\langle00|.
$$

Here $P$ denotes a projector, with the global past already suppressed. Let $Z=\mathrm{diag}(1,-1)$, $X=H\otimes Z\otimes I$, $Y=K\otimes I\otimes Z$ and

$$
 W_t=\tfrac14(I+tX+tY),\qquad t\ge0. \tag{1}
$$

**Theorem.** The valid range is $0\le t\le1/\sqrt{2}$. Every process in that range is extensibly causal. Causal separability holds exactly for $t\le1/2$. In particular the full-rank matrix $W_{3/5}$ has no purification in the sense of Araújo et al. This reproduces the negative answer of [Turturean and Bao, Eq. (9)](https://github.com/physical-superintelligence/oqp-batch-2026/tree/e5dd29ca987a15c883f3a19a97372acf155b617c/oqp43-extensible-causality) by a different family. The question is PC-90314, also [Open Quantum Problems, Problem 43](https://oqp.iqoqi.oeaw.ac.at/are-all-extensibly-causal-processes-purifiable).

**Quantitative result.** The endpoint $t=1/\sqrt2$ attains the greatest possible robustness $\sqrt2-1$ against mixing with the process's own output average among **all** valid bipartite processes diagonal on two binary outputs. At uniform input background this is ordinary random robustness. Thus restricting this class to extensibly causal processes does not decrease that maximum. Sections 6–7 prove these statements and compare the earlier example.

The proof distinguishes decompositions of probabilities, for which we will build a transport plan, from one decomposition of the process operator, which a witness will rule out.

## 1. Process validity

$H^2=K^2=P$, $HK+KH=0$. In each output block $s,r=\pm1$ the matrix $4W_t$ is $I+t(sH+rK)$, with eigenvalues $1,1,1+\sqrt2t,1-\sqrt2t$. Its full trace after division by four and summation over outputs is four.

We use positive unnormalised Choi matrices with the trace pairing. For the link-product convention, after discarding unobserved local outputs use the full transpose of each local Choi matrix and pair against $W_t\otimes\rho$ with the input extension $\rho$. Equivalently transpose both sides of the pairing. This convention never calls for a partial transpose of the shared state. The trace over the lab output of the sum of the local instrument matrices is the identity on the lab input and its extension.

For deterministic operations the identity term contributes one on any normalised shared input. In $X$ Bob's output carries identity, so his trace-preserving operation leaves identity on his inputs in this pairing, and $\operatorname{Tr}_{B_I}H=0$. Likewise $\operatorname{Tr}_{A_I} K=0$ kills the $Y$ term. This works for all input extensions. If auxiliary outputs are kept, the linked map is CP by positivity of the Choi contraction (sandwich the tensor product of positive operators by maximally entangled vectors on the linked wires). Discarding those outputs gives the preceding trace test on every input state. Hence the map is TP as well.

## 2. Operator-level obstruction

A process of order $A\prec B$ has identity on $B_O$ as a tensor factor. This follows also from the last-slot trace condition for a comb. For $B\prec A$ the identity is on $A_O$. Use the witness
$$
 S=P\otimes I_{A_OB_O}-X-Y .
$$
Its trace over $B_O$ has blocks $2(P-sH)\succeq0$, and its trace over $A_O$ has blocks $2(P-rK)\succeq0$. Thus its pairing with every positive mixture of the two orders is nonnegative. Yet
$$
 \operatorname{Tr}(SW_t)=2-4t. \tag{2}
$$
Indeed $\operatorname{Tr}(X^2)=\operatorname{Tr}(Y^2)=8$ and the distinct terms are trace orthogonal. Conversely for $t\le1/2$ take the equal mixture of $(I+2tX)/4$ and $(I+2tY)/4$. Each is positive, valid by Section 1's trace argument, and of the indicated order by identity on the later output.

By [Yokojima, Quintino, Soeda and Murao, Corollary 1](https://arxiv.org/abs/2003.05682), every purifiable bipartite process with trivial external past and future is causally separable. In their decomposition of the purifying unitary into ordered sectors, discarding the future kills the cross terms, and fixing the past gives subnormalised ordered components. Their hypotheses apply here, including auxiliary past and future of arbitrary finite size in the proposed purification. This rules out purification whenever (2) is negative. We still need causality under *arbitrary* input extensions.

## 3. Rectangle criterion for a causal model

This is the equal-weight instance of the allocation argument of Turturean and Bao, Lemma 1. We give details to specify the quantifiers.

Let $p_{xy}(a,b)$ be conditional distributions. Suppose there are probability vectors $\alpha_x,\beta_y$ such that for all settings and all subsets $A,B$ of their respective outcome alphabets,
$$
 p_{xy}(A,B)\ \le\ \tfrac12(\alpha_x(A)+\beta_y(B)). \tag{3}
$$
Here $p(A,B)$ means mass on $A\times B$, and $*$ means the entire alphabet.

For fixed $x,y$ send unit flow from a source to outcome cells with capacities $p_{xy}(a,b)$. Each cell has edges of capacity two to its row and its column. From row $a$ to the sink the capacity is $\alpha_x(a)/2$, and from column $b$ it is $\beta_y(b)/2$. In any cut costing less than one, all endpoints of the source-side cells have to be on the source side. With $A,B$ their row and column sets, the mass of those cells is at most $p_{xy}(A,B)$. By (3) the endpoints cost at least that mass, and the source edges to the remaining cells cost the rest. This contradiction proves unit flow by max-flow min-cut. The total sink capacity is one, so all sink edges saturate.

Let $R_{xy},T_{xy}$ be the cell masses routed to rows and columns. Then
$$
 p_{xy}=\tfrac12(2R_{xy})+\tfrac12(2T_{xy}),\quad
 2R_{xy}(a,*)=\alpha_x(a),\qquad 2T_{xy}(*,b)=\beta_y(b).
$$
Both conditional tables are normalised. The first has no signal to Alice from Bob, the second none to Bob from Alice. This is **one causal decomposition across settings**. Plans can be chosen separately because the first-party marginals and mixture weights have already been fixed across settings.

The finite version suffices for causal inequalities. For measurable outcome spaces the same construction works for each setting pair by compactness. Seek a row fraction $0\le g\le1$ in $L^\infty(p_{xy})$, with the row marginal of $g\,p_{xy}$ equal to $\alpha_x/2$ and the column marginal of $(1-g)p_{xy}$ equal to $\beta_y/2$. Each event imposes a weak-star closed equality on a weak-star compact order interval. Every finite subcollection is feasible by partitioning into its atoms on each side, applying the finite construction, and using a constant fraction on each product atom (zero on null atoms). This gives all the equalities at once.

## 4. Reduction of arbitrary instruments

Fix any finite ancillary state and any instrument families. Discard local auxiliary outputs. Equation (1) is diagonal in the two output signs. The diagonal blocks $C_{a,s}$ of Alice's instrument matrices, indexed by outcome $a$ and output sign $s$, are positive on her input and ancilla and sum over both indices to identity. Bob has $D_{b,r}$ with the same properties. Thus only a pair of local POVMs on enlarged inputs is needed.

Purify the shared state locally by assigning the purifying register to one party, leaving it untouched. Use local Naimark dilations for the POVMs, with local flags in fixed pure states. Explicitly the isometry $v\mapsto\sum_j \sqrt{E_j}v\otimes|j\rangle$ for effects $E_j$ extends to a unitary with a fixed initial flag. Pulling the flag projections back gives orthogonal projectors with the desired compression. These choices can be made per setting. The product of the two compressions preserves every paired probability. Denote the resulting pure ancillary vector, flags included, by $\psi$. Below $C_{a,s},D_{b,r}$ denote the dilated projectors. Everything on one lab commutes with everything on the other.

Fix $x,y,A,B$, suppress settings, and set
$$
 C=\sum_{a\in A,s} C_{a,s},\quad U=\sum_{a\in A,s}s C_{a,s},\qquad
 D=\sum_{b\in B,r} D_{b,r},\quad V=\sum_{b\in B,r}r D_{b,r}.
$$
Then $C,D$ are projections, $U=CU=UC$, $V=DV=VD$ are Hermitian contractions. Write $\Psi=|\psi\rangle\langle\psi|$, $v_{ij}=|ij\rangle|\psi\rangle$. The baseline table $p_0$ at $t=0$ has nonsignalling marginals $\alpha_x,\beta_y$ because the measured state is $I_{A_IB_I}/4\otimes\Psi$. The correction is
$$
 4(p_t(A,B)-p_0(A,B))=
 t\,\operatorname{Tr}\big[(H\otimes\Psi)UD+(K\otimes\Psi)CV\big]. \tag{4}
$$
In the first term replace $D$ by $-(I-D)$ because the omitted term acts trivially on $B_I$ apart from $H$, which traces to zero there. In the second replace $C$ by $-(I-C)$ for the analogous reason on $A_I$.

## 5. Charging input flips to the other two input labels

Put $e_{ij}=C(I-D)v_{ij}$ and $f_{ij}=(I-C)Dv_{ij}$. Define
$$
 m_{ij}=\|e_{ij}\|^2+\|f_{ij}\|^2=\|(C-D)v_{ij}\|^2,\quad
 E=m_{00}+m_{11},\quad O=m_{01}+m_{10}.
$$
The equality uses orthogonality. After the replacements in (4), $U(I-D)=C(I-D)U C(I-D)$ and $(I-C)V=(I-C)D V(I-C)D$. The two off-diagonal terms in each of $H,K$ therefore give
$$
 4|p_t-p_0|\le 2t\left(
 |\langle e_{11},Ue_{00}\rangle|+
 |\langle f_{11},Vf_{00}\rangle|\right). \tag{5}
$$

For $i=0,1$ split $e_{ii}$ by **Bob's input qubit** into the component with label $i$ (stay) and the component with label $1-i$ (flip). Split $f_{ii}$ by **Alice's input qubit** in the same way. Let $a$ be the sum of squared norms of the four flip components. The stay components have total squared norm $E-a$.

1. Because $U$ acts on Alice, the two components in the first inner product must have matching Bob labels. Each surviving term pairs one flip with one stay. The analogous fact holds for $V$ acting on Bob. Each of the four flip norms is thus paired with exactly one distinct stay norm. Contraction and Cauchy–Schwarz bound the parenthesis in (5) by $\sqrt{a(E-a)}$.
2. **$a\le O$.** Write $D_{ki}=\langle k|D|i\rangle$ for blocks on Bob's ancillary register in this paragraph, and $C_{ki}$ for Alice's. The flip norm for $e_{ii}$ is bounded by $\|(I\otimes D_{1-i,i})\psi\|$ since $C$ is an opposite-lab contraction. For $f_{ii}$ it is bounded by $\|(C_{1-i,i}\otimes I)\psi\|$. On $v_{ij}$ with $i\ne j$, project $(C-D)v_{ij}$ onto the two mutually orthogonal input labels $jj$ and $ii$. The projected vectors have respective ancillary parts $(C_{1-i,i}\otimes I)\psi$ and $-(I\otimes D_{1-j,j})\psi$. Both squares are counted in $m_{ij}$. Summing over $01,10$ covers all four upper bounds once. This works for arbitrary Schmidt rank.

Now $(E+a)^2-8a(E-a)=(E-3a)^2$. Hence
$$
 4|p_t-p_0|\le 2t\sqrt{a(E-a)}
 \le \frac{t}{\sqrt2}(E+a)\le \frac12(E+O). \tag{6}
$$
No division by mismatch is needed. Finally
$$
 (E+O)/4=p_0(A,\bar B)+p_0(\bar A,B)=
 \alpha_x(A)+\beta_y(B)-2p_0(A,B).
$$
Together with (6) this is exactly the upper bound (3) for $p_t$. Section 3 now gives a causal model for every finite shared state and all instruments. The choice $t=3/5$ satisfies $1/2<t<1/\sqrt2$, completing the counterexample.

## 6. Sharp bound with binary output signs

Allow any finite input dimensions, with trivial global past and future. Consider the class of processes block diagonal in a fixed local basis of each of the two output qubits. Index blocks by $s,r\in\{-1,1\}$. Every member has blocks
$$
 W_{sr}=R+sA+rB,\quad R\succeq0,\quad \operatorname{Tr}R=1,\quad
 \operatorname{Tr}_{B_I} A=\operatorname{Tr}_{A_I} B=0. \tag{7}
$$
Indeed start with the expansion $R+sA+rB+srD$. Test against deterministic channels measuring arbitrary binary POVMs $(I+sL)/2,(I+rM)/2$ and emitting the corresponding basis labels. The trace pairing must equal one for all Hermitian contractions $L,M$. The constant, two linear and bilinear coefficients give (7) and $D=0$, since products span. Conversely, positive blocks satisfying (7) pass the argument of Section 1.

Define $\mathcal R(W)$ to be the least $h\ge0$ for which
$$
 (W+hR\otimes I_{A_OB_O})/(1+h)
$$
is causally separable. $R$ is the uniform average of the four output blocks. Mixing retains the whole input background. If $R=I/(d_{A_I}d_{B_I})$ this parameter is the usual white-noise robustness, in the convention of noise mass divided by original mass. The corresponding fraction of the total is $h/(1+h)$.

**Upper bound.** Every vector in $\ker R$ lies in the kernel of every positive block, by averaging. Thus $A,B$ are supported on $\mathrm{supp}\,R$. On that support put $G=R^{-1/2}AR^{-1/2}$ and $J=R^{-1/2}BR^{-1/2}$. The four inequalities $I+sG+rJ\succeq0$ imply $-I\preceq G\pm J\preceq I$. Squaring these Hermitian contractions and averaging gives $G^2+J^2\preceq I$. No commutation is needed. In fact
$$
 (|G|+|J|)^2=2(G^2+J^2)-(|G|-|J|)^2\preceq2I.
$$
Consequently $|G|+|J|\preceq\sqrt2 I$. Set
$$
 R_A=R^{1/2}|G|R^{1/2},\qquad R_B=\sqrt2 R-R_A .
$$
Extend by zero off the support. Then $R_A\pm A$ and $R_B\pm B$ are positive. In the original coordinates the noisy blocks at $h=\sqrt2-1$ split as
$$
 \frac{R_A+sA}{\sqrt2}+\frac{R_B+rB}{\sqrt2}.
$$
The first summand has identity on Bob's output, the second on Alice's. The partial traces in (7) are unchanged before the common rescaling. Hence each summand is a subnormalised ordered process of weight $\operatorname{Tr}(R_A)/\sqrt2$ or $\operatorname{Tr}(R_B)/\sqrt2$, respectively. Zero-weight terms vanish. The congruence on the support was used only for positivity estimates.

**Attainment.** In (1) background noise replaces $t$ by $t/(1+h)$. Equation (2) and the converse split give
$$
 \mathcal R(W_t)=\max(0,2t-1).
$$
The maximum $\sqrt2-1$ is attained by $W_{1/\sqrt2}$ in dimension two on all four ports, even with extensible causality and uniform background imposed simultaneously. The noise fraction of the final mixture at that point is $1-1/\sqrt2$. No ceiling for general white noise with a nonuniform background or arbitrary coherent outputs is inferred.

## 7. Explicit comparison

In the order of (7), [Turturean and Bao's Eq. (9)](https://github.com/physical-superintelligence/oqp-batch-2026/tree/e5dd29ca987a15c883f3a19a97372acf155b617c/oqp43-extensible-causality) has $R=\operatorname{diag}(9,3,3,1)/16$, $A=I\otimes Z/20$ and $B=Z\otimes\sigma_x/20$, where $\sigma_x$ is the usual one-qubit Pauli matrix. The two signalling terms have norm $1/20$ each. Add white noise $h=3/20$, so the new unnormalised background has minimum eigenvalue $1/16+3/80=1/10$. Splitting it equally covers both terms, proving a white-noise robustness **upper bound** $3/20$ for that particular example. Already $W_{3/5}$ has exact white-noise robustness $1/5$. The comparison is of ordinary white noise, with the same four dimensions and normalisation. It does not claim to optimise over deformations of their example.

As a contrast in observable behaviour, the Oreshkov–Costa–Brukner process has uniform background and output terms proportional to $I\otimes Z$ and $Z\otimes\sigma_x$. With coefficients $1/(4\sqrt2)$ these give the same random robustness $\sqrt2-1$ by the witness argument of Section 2 with $P=I$ and these two anticommuting input unitaries in place of $H,K$. Its causal game score $(1+1/\sqrt2)/2$ exceeds $3/4$. Equal, extremal resistance to white noise in the stated class is therefore compatible both with a causal-inequality violation and with an impossibility of any such violation under arbitrary ancillary input extensions.
