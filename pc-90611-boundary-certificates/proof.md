# Sharp logarithmic order for missed boundary events with bounded witnesses

## 1. Statement and scope

Use the probability space of [PC-90611](https://openrsi.foundation/openrsi-physics/commons/p/PC-090611/). Write $H$ for the event that the open component of $o$ meets $B$, and $F$ for the event that it meets $B$ but no reached $b\in B$ has $A_b$ occurring. Let $H_k$ denote the event of an open path of length at most $k$ from $o$ to $B$. Let $T=\log(1/\varepsilon)$ and let $k\ge1$ be an integer.

**Theorem.** For arbitrary finite loopless multigraphs, all $p\in(0,1)$ and all the events allowed in the problem, if $\Pr(H)>0$, then
$$
\Pr(F\mid H)\le
\Pr(H\setminus H_k\mid H)
+3\varepsilon\,[1+16k(1+T)]^k\,\Pr(H_k\mid H). \tag{1}
$$
The same bound holds with any subfamily of paths of length at most $k$ in the definition of $H_k$.

Let $D_k(\varepsilon)$ be the supremum in the problem restricted to instances with $H=H_k$ almost surely. Then
$$
\varepsilon(T/k)^k\ \le\ D_k(\varepsilon)\
\le\ \min\{1,3\varepsilon[1+16k(1+T)]^k\}. \tag{2}
$$
Thus for **every fixed** $k$ the order is $\Theta_k(\varepsilon\log^k(1/\varepsilon))$. Even trees require the power $k$. Both the graph size and the number of boundary vertices are unrestricted. This concerns the length of an available **open** witness when there is a hit. A short distance in the original graph alone would not suffice. For example, a sufficient deterministic condition is that all simple paths starting at $o$ and ending on their first visit to $B$ have length at most $k$.

This is a partial result on [Flammant's Conjecture 2.2](https://arxiv.org/pdf/2609.03492v2#page=3). The upper bound also gives convergence along families with $k=o(T/\log T)$ and $\Pr(H\setminus H_k\mid H)=o(1)$ as $T\to\infty$. Indeed $k\log(1+16k(1+T))=o(T)$ in this range. The argument gives no uniform control of the long-path term on unrestricted graphs.

## 2. A certificate estimate

Consider a finite family $\mathcal S$ of subsets of independent Bernoulli coordinates, each of size at most $k$. Take their common success probability $p$ for simplicity. Let $I_S$ indicate that all bits of $S$ are one and $P_S=p^{|S|}$. Let $J=\{\exists S\in\mathcal S:I_S=1\}$. A certificate $S$ has an associated event $A(S)$ with
$$
\Pr(A(S)^c\mid I_S=1)\le\varepsilon. \tag{3}
$$
There are no joint assumptions on these events. We bound the event $F'$ of $J$ with no open certificate having its associated event. If the family is empty this is trivial. Repeated sets can be reduced to a single representative when bounding failure from above.

Set $a=16k(1+T)$ and $c_U=P_U a^{k-|U|}$ for each subset $U$ of a certificate, including $\varnothing$. Start with all $w_S=0$ and impose
$$
w_S\ge0,\qquad W_U=\sum_{S\supseteq U}w_S\le c_U. \tag{4}
$$
Visit the certificates in any order. Increase each $w_S$ by the smallest slack $c_U-W_U$ over $U\subseteq S$. Some constraint in $S$ is now tight and remains tight. Calling such a tight set a core, every certificate contains a core. In particular $W=W_\varnothing>0$.

### Conditional completion counts

For $U$ contained in a certificate, condition on $I_U=1$. On the remaining independent bits consider
$$
Y_U=\sum_{S\supseteq U} (w_S/P_S)\,I_{S\setminus U},\qquad
m_U=\mathbb E_U Y_U=W_U/P_U .
$$
Here and below the subscript $U$ denotes that conditional law. Its second moment is
$$
\mathbb E_U Y_U^2
=P_U^{-2}\sum_{S\supseteq U} w_S
\sum_{R\supseteq U} \frac{w_R}{P_{(R\cap S)\setminus U}} . \tag{5}
$$
For a fixed $S$ group the inner sum by $D=(R\cap S)\setminus U$. The $D=\varnothing$ part is at most $W_U$. Each nonempty group is at most $W_{U\cup D}/P_D\le P_U a^{k-|U|-|D|}$. Write
$$
\beta=(1+1/a)^k-1\le 2k/a .
$$
The last inequality uses $k/a\le1$. The total contribution to (5) from all ordered pairs with overlapping residual sets is at most
$$
\Delta_U\le m_U a^{k-|U|}\beta, \tag{6}
$$
where $\Delta_U$ denotes precisely that contribution. It includes each diagonal with nonempty residual support.

At the empty set, (5) gives $\mathbb E Y_\varnothing^2\le W^2+Wa^k\beta\le Wa^k(1+\beta)$. Since $Y_\varnothing$ vanishes off $J$, Cauchy–Schwarz gives $W\le a^k(1+\beta)\Pr(J)$. Consequently
$$
\begin{aligned}
\sum_{U\ \mathrm{core}}P_U
&=\sum_{U\ \mathrm{core}} a^{|U|-k}W_U\\
&\le \sum_{S\in\mathcal S}w_S a^{-k}(1+a)^{|S|}
\le W(1+1/a)^k\\
&\le (a+1)^k(1+\beta)\Pr(J).
\end{aligned} \tag{7}
$$

## 3. Exponential lower tail and arbitrary marks

We supply the weighted form of the Janson lower-tail argument used here. See [Janson and Warnke](https://arxiv.org/abs/1406.1248) for background on lower tails. Under a fixed conditioning in §2 let $Y=Y_U=\sum_i X_i$ be the weighted count, with $X_i$ nonnegative multiples of all-open indicators. Write $m=m_U$ and $\Delta=\Delta_U$. For $t\ge0$, $L(t)=\mathbb E_U e^{-tY}$ satisfies
$$
-L'(t)\ge (m-t\Delta)L(t).
$$
Indeed split $Y=Y_i^0+Y_i^1$ into summands disjoint from the support of $X_i$ and summands overlapping it. A constant term has empty support. Using $e^{-u}\ge1-u$ on $tY_i^1$ gives
$$
\mathbb E_U X_i e^{-tY}\ge
\big(\mathbb E_U X_i-t\mathbb E_U[X_iY_i^1]\big)\mathbb E_U e^{-tY_i^0}.
$$
Here $X_i$ is independent of $Y_i^0$, and the increasing function $X_iY_i^1$ has nonpositive covariance with the decreasing function $e^{-tY_i^0}$. This product-measure fact follows by conditioning one bit at a time, using the opposite order of the two conditional means. For a nonnegative bracket replace the last expectation by the smaller $L(t)$. For a negative bracket use nonnegativity of the left side. Summing proves the differential inequality. Integrating and applying Markov at $t=m/(2\Delta)$ gives
$$
\Pr_U(Y<m/2)\le \exp(-m^2/(8\Delta))
$$
when $m,\Delta>0$. If $\Delta=0$ all positive terms are constant, so the lower tail is empty.

For a core, $m=a^{k-|U|}>0$. Thus (6) gives $\Delta\le m^2\beta$, and the lower tail is bounded by $\exp(-a/(16k))=\varepsilon/e$. Meanwhile the conditional expected weight of open but failed completions is
$$
\mathbb E_U\sum_{S\supseteq U}(w_S/P_S) I_{S\setminus U}\mathbf1_{A(S)^c}
=\sum_{S\supseteq U}\frac{w_S}{P_U}\Pr(A(S)^c\mid I_S=1)
\le\varepsilon m .
$$
This equality uses $U\subseteq S$. It needs no independence of the marks, even conditionally. On $F'$ every counted completion fails. Hence $\Pr_U(F')\le 2\varepsilon+\varepsilon/e$ by Markov and the lower tail. Each outcome in $F'$ opens some core, so by (7)
$$
\Pr(F')\le(2+1/e)(1+\beta)\varepsilon(a+1)^k\Pr(J)
\le3\varepsilon(a+1)^k\Pr(J).
$$
Here $\beta\le1/8$. The normalization by $\Pr(J)$ works even for rare hits.

## 4. Application and sharpness

Use the edge sets of simple open-path candidates of length at most $k$ from $o$ to $B$, with the endpoint's $A_b$ as mark. A zero-length path gives an empty certificate. Conditioning on an all-open certificate forces its bits to one and leaves the others independent, so the assumed monotonicity of $f_b$ proves (3) by averaging. Parallel edges are distinct coordinates. Since $F\cap H_k\subseteq F'$ and $J=H_k$, adding the remaining long-hit probability proves (1).

For the lower bound take a rooted tree of depth $k$ with $m\ge2$ children per internal vertex and all leaves in $B$. Set $p=1-\varepsilon^{1/(k(m-1))}$. At each leaf $b$ let $A_b$ require at least one open **sibling edge** along its path: at some ancestor on the path an edge to a child other than the child leading to $b$ must be open. These events are increasing and each has failure probability $(1-p)^{k(m-1)}=\varepsilon$.

If exactly one outgoing child edge is open at each successive vertex along the reached path, a single leaf is reached and it fails. For a prescribed path this costs $p^k\varepsilon$, with all edges in disjoint side subtrees unrestricted. The $m^k$ path events are disjoint. Dividing by the hit probability, which is at most one, gives a conditional lower bound $\varepsilon(mp)^k$. Letting $m$ tend to infinity gives (2), since $mp\to T/k$. No assumption about independent marks is used in either direction.

## 5. Two extensions and the remaining obstruction

**Independent gates.** The certificate proof applies unchanged to independent bits with different parameters in $(0,1)$, using $P_S=\prod_{i\in S} p_i$ everywhere. Thus each edge of a bounded-witness network may be replaced by an arbitrarily large two-terminal graph, including a nonplanar one, provided that different replacements have disjoint edge sets and their internal vertices have no outside attachments. Keep the original origin and boundary. Use the connection between the two ports as a bit. The bits are independent, and conditioning on the gates of one certificate being on conditions the original product space on an increasing event. Positive association with the original $f_b$ gives (3). A deterministically closed gate can be deleted. Any actual connection between original vertices can be compressed into a walk of active gates and then simplified. The bound now uses the number of gates, even if every available open path has arbitrarily many physical edges.

**Composition across independent layers.** Here is another sufficient condition for unbounded path lengths. For a finite indexed family of hit events $U_i$ on one product space suppose the conditional miss bound $d_1(u)$ holds for every subfamily and all increasing conditional marks of individual mean at least $1-u$. Define $V_i,d_2$ on an independent second product space with the same index set. For $U_i\cap V_i$ the corresponding bound for error $\varepsilon$ is
$$
d_1(\varepsilon/t)+d_2(t),\qquad \varepsilon<t<1. \tag{8}
$$
Marks may depend on both layers and additional shared randomness. To see this, write $x,y$ for the layers, and $q_i(x)$ for the conditional failure probability given $x$, averaging the entire second layer and the extra randomness. Each $q_i$ is decreasing, so $q_i\le t$ is an increasing mark with failure probability at most $\varepsilon/t$. Fix $y$ and apply the first estimate to the indices satisfying $V_i(y)$. After averaging, a hit without any hit of index $i$ with $q_i(x)\le t$ costs at most $d_1(\varepsilon/t)$ times the total hit probability. Now fix $x$ and apply the second estimate with the original marks to the indices satisfying both $U_i(x)$ and $q_i(x)\le t$. Their conditional means meet the requirement. Averaging bounds the remaining failure by $d_2(t)$ times at most the total hit probability. This proves (8), ignoring empty subfamilies.

For instance, take a network of independent gates as above with bounded witness length to a set of ports. At each port attach a separate planar graph meeting the network only there. Put the port and that graph's targets on its outer face. A target hit is the conjunction of the port hit and the corresponding planar hit. The first estimate holds for subfamilies if the gate-length hypothesis holds for **each port individually**. For repeated port indices one may keep one representative per port for an upper bound. The second estimate holds with $d_2(t)=2\sqrt t$ by [Flammant, Theorem 2.3](https://arxiv.org/pdf/2609.03492v2#page=3) applied to the planar graphs joined at their ports into one auxiliary root, which gives exactly their joint vector of hits. Thus (8) with $t=\sqrt\varepsilon$ proves convergence for this class with arbitrarily many ports and targets, arbitrarily long local paths and arbitrary dependence of marks across the graph.

The unrestricted question allows repeated use of the same edge variables by different layers. In that case fixing $y$ need not leave the original first-layer law. Neither the compression nor (8) supplies a decomposition with controlled parameters for all graphs.
