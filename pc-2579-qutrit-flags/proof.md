# A fixed qutrit protocol with a contradiction for every starting record

## 1. Answer and scope

**Yes, in the general compatibility pattern allowed by [PC-2579](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2579).** There is one fixed quantum protocol, with a logical qutrit, a three-valued starting record and 45 binary records. For each of the three possible values of the starting record, the same compatible-pair rules force opposite values of a binary record. No run is discarded. All interactions, including those used to reason about the other two values, are fixed in advance.

We use the default predictions and rules of [Nurgalieva and Vilasini, Definitions 9–13 and Section 7](https://arxiv.org/pdf/2502.03874). The construction uses multiple overlapping contexts. It also yields a sharp length bound for direct projective implication chains. Section 6 distinguishes the single-cycle version of Definition 14 from more general support arguments. The affirmative answer uses the second alternative in the question. It makes no claim that an arbitrary multivalued chordless cycle admits a strongly contextual quantum model.

The contradiction concerns what an agent can infer **after dropping the setting labels**. The labeled predictions are consistent quantum predictions.

## 2. An implication chain for one event

Take a real unit vector $\psi$ in $\mathbb R^3\subset\mathbb C^3$. For any real unit ray $v_0$ with $|\langle\psi,v_0\rangle|^2=p\in(0,1/2)$ choose its sign so that
$$
 v_0=\sqrt p\,\psi+\sqrt{1-p}\,u,\quad u\perp\psi.
$$
Choose a unit vector $w$ orthogonal to $\psi,u$ and put $t=p/(1-p)$. Choose an integer $l\ge2$ and an angle $\alpha$ such that
$$
 -\cos(l\alpha)\cos^l\alpha=t,\qquad
 \frac{\pi}{2l}<\alpha\le\frac{\pi}{l+1}. \tag{1}
$$
This is possible whenever $t\le\cos^{l+1}(\pi/(l+1))$ by continuity at the two endpoints. The upper bound tends to one as $l$ increases. The function on the left is strictly increasing in the open interval since its derivative is $l\cos^{l-1}\alpha\sin((l+1)\alpha)$.

Write $c=\cos\alpha$. For $0\le j\le l$ define
$$
 u_j=\cos(j\alpha)u+\sin(j\alpha)w,\qquad
 q_j=\psi+t^{-1/2}c^j u_j,\quad v_j=q_j/\|q_j\|.
$$
Let $P_j$ be the orthogonal projector onto $v_j$. Ask the binary question with yes projector $P_j$, and use $P_j$ also for the yes event. For $1\le j\le l$ let $B_j$ be the yes projector of another binary question, onto the nonzero vector
$$
 b_j=(I-P_j)\psi=\psi-q_j/\|q_j\|^2 .
$$
Three facts prove the chain.

1. $\langle q_{j-1},q_j\rangle=1+t^{-1}c^{2j}=\|q_j\|^2$, so $P_{j-1}B_j=0$. Thus $P_{j-1}=1$ implies $B_j=0$.
2. $B_jP_j=0$ and $(B_j+P_j)\psi=\psi$. Thus $B_j=0$ implies $P_j=1$ on this input. Compatibility holds on every input.
3. $\langle q_0,q_l\rangle=1+t^{-1}c^l\cos(l\alpha)=0$. Thus $P_l=1$ implies $P_0=0$.

The pairs commute. Every antecedent has positive probability since $\Pr(P_j=1)=1/(1+t^{-1}c^{2j})$ and $\Pr(B_j=0)=\Pr(P_j=1)$. Hence these are atomic probability-one inferences on compatible pairs. There are $2l+1$ links from $P_0=1$ to $P_0=0$. Alone this only gives a conditional contradiction.

## 3. Covering every starting value in one experiment

Fix $\psi=(1,1,1)^\top/\sqrt3$. Let $R$ be the computational basis measurement with outcomes $a=1,2,3$. For each $a$ use Section 2 with $v_0=e_a$, the corresponding coordinate ray, $u=(e_a-\psi/\sqrt3)/\sqrt{2/3}$ and $w=\psi\times u$. Each has $p=1/3$, $t=1/2$. Take $l=7$, using the unique solution of (1) in the indicated interval. It exists since
$$
 \cos^8(\pi/8)=((2+\sqrt2)/4)^4>1/2.
$$
Use superscripts $a$ on all these binary agents. The three $P^a_0$ measurements are separate binary coarse grainings of $R$. The pair $(R,P^a_0)$ is compatible and $R=a$ implies $P^a_0=1$.

Take the following fixed chronological order. For $a=1,2,3$ in succession perform the list
$$
 P^a_7,\ B^a_7,\ P^a_6,\ B^a_6,\ \ldots,\ P^a_1,\ B^a_1,\ P^a_0 .
$$
Finally perform $R$. Records are labeled by the agents, so each binary agent acts once. The last agent starts the reasoning. Whichever value $a$ this agent obtains, the available implications include
$$
 R=a\ \Rightarrow\ P^a_0=1\ \Rightarrow\ B^a_1=0\
 \Rightarrow\ P^a_1=1\ \Rightarrow\ \cdots\
 \Rightarrow\ B^a_7=0\ \Rightarrow\ P^a_7=1\ \Rightarrow\ P^a_0=0 . \tag{2}
$$
There is one initial implication and 15 links inside the chosen chain. The three mutually exclusive starting values each have probability $1/3$ and exhaust the probability space. The choice of which inferences to read depends on the value. The physical operations and their order do not.

In particular the full three-valued measurement is never assumed compatible with all the neighbors of one of its coarse grainings. Only its pair with the corresponding binary flag is used. The pattern has more than a single cycle, including the compatible flags.

## 4. A common protocol with coherent memories

We give the measurement interactions explicitly to check compatibility in a multi-agent setup. For each position $j$ of the fixed list, including the last, let $(E_{j,a})_a$ be its prescribed logical PVM. For the controlled shifts index outcomes cyclically, relabeling the three values of $R$ if necessary. Each agent has a fresh memory of that outcome size initialized to zero. Let $X_j$ be its cyclic shift and set
$$
 U_j=\sum_a E_{j,a}\otimes X_j^a,\qquad W_0=I .
$$
All unmentioned factors are identities. At step $j$ use the physical premeasurement
$$
 V_j=W_{j-1}U_jW_{j-1}^\dagger,\qquad W_j=V_j W_{j-1}=W_{j-1}U_j .
$$
Here $W_{j-1}$ is the fixed coherent prefix. Thus $V_j$ couples the fresh memory to the projectors $W_{j-1}E_{j,a}W_{j-1}^\dagger$ acting on the system and earlier labs. These are permitted coherent interventions. There is no access to future memories and no selection of a new circuit based on a setting or outcome. At setting zero apply just $V_j$. At setting one apply it and read its pointer projectively.

Let $D_{j,r}$ be the physical pointer projection onto value $r$. In the common input frame the corresponding record projection is
$$
 H_{j,r}=W_j^\dagger D_{j,r}W_j
       =U_j^\dagger D_{j,r}U_j
       =\sum_a E_{j,a}\otimes |r-a\rangle\langle r-a|_j . \tag{3}
$$
The second equality holds since the earlier prefix leaves memory $j$ untouched. For any selected readouts $j_1<\cdots<j_s$ the branch operator equals $W_{\rm end}H_{j_s,r_s}\cdots H_{j_1,r_1}$ by cancellation of the intervening coherent prefixes. This is an operator identity even if some earlier memories were read. In particular the default setting selecting just a pair gives the corresponding sequential projection probabilities.

Whenever the logical PVMs of a pair commute, their input-frame PVMs (3) commute on the entire space, including arbitrary initial memories. The default pair probabilities are then given by products of commuting projections, and the marginal of each equals its default single-agent probability for every initial state. This supplies the primed measurements required by Definition 11. On the ready-memory sector they reduce to the stated logical PVMs. Consequently every compatibility and probability used in (2) is realized by the same setup.

To spell out the knowledge step, denote the successive agents along a prefix of (2) by $A_0=R,A_1,A_2,\ldots$. For the edge from $A_j$ to $A_{j+1}$ let $\phi_j$ be its conditional statement under the default setting for that pair. Common knowledge of the protocol supplies the nested knowledge $K_{A_0}\cdots K_{A_j}\phi_j$ as in the Section 7 derivation of the source. Each adjacent pair is compatible, so the trust rule removes the innermost operator successively until $K_{A_0}\phi_j$ is obtained. This works also for the last edge, whose consequent concerns the previously used flag. Each atomic conditional mentions only its own pair. Dropping the setting labels identifies the occurrence of one outcome in successive conditionals. The distribution axiom and the observed value $R=a$ then give the last agent both values of the same flag. No direct trust between nonadjacent agents or single joint measurement of the entire list is invoked.

## 5. A sharp bound for one projective chain

Suppose a chain of $m$ certainty implications goes from a yes event to its complement on one common quantum state, represented by projections $A_0,\ldots,A_m=I-A_0$ with consecutive projections commuting. A no event is represented by the complementary projection. Purify the state to $\xi$ if necessary. Let $p_i=\langle A_i\rangle$ on $\xi$, with $p_0>0$. We have $A_{i+1}A_i\xi=A_i\xi$, hence $0<p_0\le p_i\le1-p_0<1$.

For $j=i+1$ or $i+2$,
$$
 \langle A_i\xi,A_j\xi\rangle=p_i.
$$
For the two-step case insert $A_{i+1}$ on the left, move it to the right using self-adjointness and use $A_{i+1}A_{i+2}\xi=A_{i+1}\xi$. No commutation of the two endpoints is needed.

Now take the centered unit vectors $z_i=(A_i-p_i I)\xi/\sqrt{p_i(1-p_i)}$ and odds $t_i=p_i/(1-p_i)$. On each of these one- or two-step links their real inner product is $\sqrt{t_i/t_j}$. Follow indices $0,2,4,\ldots$ appending $m$ if odd. The $h=\lceil m/2\rceil$ consecutive angles $\theta_i$ on this shortened path are in $[0,\pi/2)$, sum to at least $\pi$ because $z_m=-z_0$, and have cosine product $\sqrt{t_0/t_m}=t_0$. For $h\le2$ such a path is impossible. Otherwise concavity of $\log\cos$ and the spherical triangle inequality give
$$
 \frac{p_0}{1-p_0}\ \le\ \cos^h(\pi/h). \tag{4}
$$
Equality is realized for $m=2h-1$ by Section 2 with $l=h-1$ and $\alpha=\pi/h$. For $p_0=1/3$, $h=7$ fails and $h=8$ works. Indeed $\cos(\pi/7)<901/1000$ and $(901/1000)^7<1/2$, while the $h=8$ inequality is strict in the other direction. The right side increases for $h>2$ by concavity of $\log\cos$ and its value zero at angle zero. The supplementary program certifies these comparisons with rational arithmetic. Thus 15 links are necessary and sufficient in this chain class. This is a bound on one route from the flag to its complement. It does not count the initial flag inference or optimize the number of agents of arbitrary protocols.

## 6. What happens to the fixed cycle rule?

Consider the direct analogue of [Definition 14](https://arxiv.org/pdf/2502.03874#page=33) with any finite alphabet, where every possible value of a single starting measurement forces successive individual outcomes around the cycle and returns a distinct value of that measurement. In the common projective setting above, choose a starting outcome of maximum probability. Along its implication route probabilities cannot decrease. The final probability cannot exceed that starting maximum. Equality on each link forces the two event projections applied to the state to be identical, since their squared difference on the state is precisely the probability difference. Distinct starting and ending outcomes of one PVM have orthogonal projected vectors, a contradiction. The argument even permits the direction to depend on the starting value.

Thus merely adding outcomes to a single deterministic tour cannot work in this setting. The construction instead uses a different cycle for each flag, an exhaustive initial record and a return to the **complement of the flag**. It answers the general-pattern existence question without asserting a classification of all possible inferences on nonbinary chordless cycles, such as reasoning by sets of possible values.

## 7. Prior work

[Cabello, Badziag, Terra Cunha and Bourennane](https://arxiv.org/pdf/1310.8330) give Hardy-type qutrit proofs for arbitrary odd cycles, including the approach of the trigger probability to one half. We use this geometry and provide an explicit tunable rotation, the length bound for the stated implication walks and an exhaustive flag construction. [Nurgalieva and Vilasini](https://arxiv.org/pdf/2502.03874#page=35) explain why the binary single-cycle version needs postselection. [Walleghem et al.](https://arxiv.org/abs/2409.05491) already give a strong-contextuality Frauchiger–Renner argument using GHZ–Mermin. Here each atomic inference has only two participating records and comes with explicit compatible-agent and setting checks. No priority for a postselection-free paradox in every framework is claimed. The bipartite game results of [Gisin, Méthot and Scarani](https://arxiv.org/abs/quant-ph/0610175) and [Zambrini Cruzeiro and Cabello](https://arxiv.org/abs/2611.36617) concern other input structures. Our construction requires no bipartite game.
