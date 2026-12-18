# An analytic bulk pressure with an obstruction to Gibbs-state preparation on a free surface

Denis Titov · Independent researcher · [PC-6968](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6968)

## 1. Answer and conventions at infinite temperature

The distinction between a bulk density and a global trace norm matters here. In the finite-range lattice class of the question we construct a **negative answer** with the following properties.

* In five dimensions a single fixed translation-invariant bulk interaction with identical finite-dimensional spins, restricted with a free boundary in one direction, has a limiting pressure analytic all along the cooling path. At the final temperature, every allowed preparation of sublinear range has trace distance at least $1/4-o(1)$ from the Gibbs state.
* A six-dimensional version, with interactions also across the extra direction, makes that trace distance tend to **one**.
* The preparation lower bounds allow an arbitrary classical distribution on product inputs, including arbitrarily long-range classical correlations. Ancillas at each site and final discarding are allowed. The range is the product of the depth and the maximum gate diameter, measured in the underlying lattice metric.
* If one requires the unnormalized free-energy density itself to have a removable limit at $\beta=0$, Section 6 gives a variant with finite site dimensions varying between one and a fixed constant. We also explain what happens if one requires identical nontrivial spins while using that literal analyticity condition.

The ordinary convention for no thermodynamic transition through $\beta=0$ uses the pressure
$$
p(\beta)=\lim_{L\to\infty}N_L^{-1}\log\operatorname{Tr}e^{-\beta H_L}.
$$
Equivalently the regularized free-energy density $-(p(\beta)-p(0))/\beta$ must be real analytic near the path. Indeed the expression $-p(\beta)/\beta$ in the question always has a simple entropy pole at zero for identical site spins of dimension $q>1$. We separate this elementary issue from the construction. For every positive temperature on the path the unnormalized free energy of our uniform-spin models is analytic. The pressure extends analytically to an open interval containing $[0,\beta_f]$ and we take $\beta_f=4$.

This addresses absence of a singularity of the **volume density** as in the card. A surface can itself undergo a transition. We do not address a strengthened hypothesis excluding surface transitions, requiring local analyticity under arbitrary perturbations, or requiring translation-invariant couplings on a fully periodic geometry with no distinguished surface.

## 2. A fixed bulk interaction

Use the unit hypercubic lattice
$$
\mathbb T_L^4\times\{1,\ldots,L\}\times U_L,
\qquad
U_L=\{0\}\ \text{or}\ \mathbb Z/L\mathbb Z .
$$
Here $\mathbb T_L=\mathbb Z/L\mathbb Z$. We write $j$ for the open direction and $u$ for the optional periodic direction. Thus $N_L=L^5|U_L|$. Only sufficiently large $L$ matter. In every four-dimensional slice $(j,u)$ use the ordinary four-dimensional toric code with one qubit on each plaquette. Store each cell at the lattice vertex where its positively oriented coordinate description starts. All chains and intersection numbers in this proof are over $\mathbb F_2$.

For every edge $e$, take the check $A_e$ equal to $X$ on the incident plaquettes. For every three-cell $c$, take $B_c$ equal to $Z$ on its boundary plaquettes. Write $S_{\alpha,j,u}$ for either kind of check. The index $\alpha$ includes the cell's position and type. There are six plaquette qubits and eight checks per vertex in a slice. Each check acts on six plaquettes. They commute by the boundary-of-boundary identity. For each check label add a separate switch qubit at its vertex. Write $Z_{\alpha,j,u}^{\rm sw}$ for its Pauli $Z$ and $P_{\alpha,j,u}=(1-Z_{\alpha,j,u}^{\rm sw})/2$. The uniform site has fourteen qubits.

Take $M=100000$. The following notation defines one interaction on the infinite lattice, then restricts it to the indicated slab. With $S=S_{\alpha,j,u}$ and $S'=S_{\alpha,j+1,u}$ let $T=I$ in five dimensions and $T=S_{\alpha,j,u+1}$ in six. Set
$$
H_L=-\sum_{\alpha,j,u}(S_{\alpha,j,u}+M Z^{\rm sw}_{\alpha,j,u})
 +\sum_{\alpha,u,\ j<L}
 \left(S Z^{\rm sw}_{\alpha,j+1,u}
       -\tfrac12 P_{\alpha,j+1,u}\,S S' T\right).
\tag{1}
$$
In the second sum $j$ runs from 1 to $L-1$. All terms are commuting, of bounded strength and fixed range, with bounded multiplicity per site. Both the bare interaction and the switch coupling have nonzero coefficients independent of $L$. There is a coupling to the checks of the next slice, and in six dimensions also to checks at $u+1$. No special term is added on the free face.

For $j<L$ the part containing the bare $-S$ and the displayed interslice terms becomes
$$
-P_{\alpha,j+1,u}\, V_{\alpha,j,u},\qquad
 V_{\alpha,j,u}=2S+\tfrac12 S S'T .
\tag{2}
$$
For $j=L$ there is no switch above and the bare checks survive. The design makes the effective bulk interactions small on cooling, while keeping a full-strength surface Hamiltonian. The large field is a convenient sufficient constant. Its size has no dependence on the lattice size.

## 3. Analyticity of the bulk pressure

Temporarily remove the terms $-\sum_{\alpha,u}S_{\alpha,L,u}$ from (1) and denote the resulting Hamiltonian by $H'_L$. The pressure difference at real $\beta$ is bounded by $8|\beta|/L$, since this many terms per unit volume have norm one. Thus the two limiting real pressures agree.

Trace over the independent switch variables in the presence of the commuting checks. If $\langle\cdot\rangle_0$ is normalized trace over the plaquette qubits, then
$$
\operatorname{Tr} e^{-\beta H'_L}
=2^{6N_L}(2\cosh M\beta)^{8N_L}
\left\langle\prod_{i}(1+W_i(\beta))\right\rangle_0,\quad
W_i(z)=\frac{e^{z V_i}-1}{1+e^{2Mz}},
\tag{3}
$$
where $i$ runs over the indices in (2). Each switch except the one at the bottom of each column appears in just one factor beyond its own field. Checks need not be independent.

For all real $\beta\ge0$ we have
$$
\|W_i(\beta)\|\le e^{-2M\beta}(e^{3\beta}-1)
\le3\beta e^{-(2M-3)\beta}<10^{-4}.
$$
There are finitely many local types and $\|V_i\|\le5/2$. A connected complex neighborhood of $[0,4]$ can therefore be chosen with $\|W_i(z)\|\le\rho=10^{-4}$ and no zero of the scalar denominators or of $\cosh Mz$. Shrink to a simply connected neighborhood if needed.

Here is a direct proof of the required uniform analytic limit. Join indices when their plaquette supports intersect. The maximum degree is at most $\Delta=500$. Indeed a check meets at most $6\cdot8=48$ checks including itself in its slice. Each $V_i$ uses at most three checks, and each check is in at most three such factors. This gives at most 432 possible overlapping indices including self. In normalized trace, products over disconnected components factor exactly.

For a finite index set $A$ denote the normalized product in (3) restricted to $A$ by $Z_A$. Expanding it gives a sum over sets of mutually nonadjacent, disjoint connected subsets $C$ with weights $w_C=\langle\prod_{i\in C}W_i\rangle_0$ of modulus at most $\rho^{|C|}$. The empty collection has weight one. For $i\in A$,
$$
Z_A=Z_{A\setminus\{i\}}+
 \sum_{i\in C\subseteq A,\ C\ {\rm connected}}w_C Z_{A\setminus N[C]},
\tag{4}
$$
where $N[C]$ is the closed neighborhood. At most $(4\Delta)^{s-1}$ connected sets of size $s$ contain $i$. Choose a spanning tree rooted there and order its children. There are at most $4^{s-1}$ rooted plane tree shapes by the depth-first parenthesis encoding and at most $\Delta$ choices per tree edge. Multiple encodings can only enlarge the bound.

Take $\delta=1/501$. By induction all $Z_A$ are nonzero and
$$
|Z_A/Z_{A\setminus\{i\}}-1|\le\delta .
$$
Indeed the ratios for smaller sets bound each quotient in the sum after division by $Z_{A\setminus\{i\}}$ by $(1-\delta)^{-501s}\le3^s$ using successive deletions. The error is at most
$$
\sum_{s\ge1}(4\Delta)^{s-1}(3\rho)^s
=\frac{3\rho}{1-12\Delta\rho}=\frac{3}{4000}<\delta .
\tag{5}
$$
This includes the induction start at $Z_\varnothing=1$. Sum the principal logarithms of the ratios along a deletion sequence. The resulting analytic logarithm vanishes at zero and is bounded by $2\delta |A|$.

For clarity about the infinite-volume limit, the ordinary real pressure of a bounded finite-range translation-invariant interaction on these boxes converges. Cutting the periodic seams costs $O(L^{D-1})$ in log partition function at fixed real $\beta$. Divide an open box into cubes of side $b$ and a leftover strip. Deleting couplings across the cuts changes the log partition function per site by $O_\beta(1/b+b/L)$. This follows by the norm bound on the sum of deleted terms, or by comparing ordered eigenvalues. The strip's own contribution is $O_\beta(b/L)$ per original site. Thus limsup and liminf differ by at most $O_\beta(1/b)$ for arbitrary $b$. This applies also to $H'_L$ by the surface comparison.

The analytic logarithm bound from (5), divided by $N_L$, is locally uniform. Together with the explicit scalar terms in (3), normal-family compactness gives subsequential analytic limits. They agree on the real interval by the preceding argument and hence agree throughout the neighborhood by the identity theorem. This proves real analyticity of the limiting pressure including at zero. We do not require a uniform complex neighborhood free of partition-function zeros for the *surface* Hamiltonian.

## 4. A uniform surface estimate at $\beta_f=4$

Fix one top slice $(L,u)$. A syndrome consists of the set of negative $A$ checks on the primal edges and negative $B$ checks on the dual edges (dual to the three-cells). We need two elementary properties of the four-dimensional toric code.

* On each lattice the possible edge sets are exactly the homologically trivial cycles, i.e. the boundaries of plaquette sets. For the primal signs this follows by the binary incidence matrix with rows $e$ and columns plaquettes. Allowed sign vectors obey precisely the dependencies of the rows, hence belong to the image of the matrix. The dual argument for the cube checks is identical under duality.
* All admissible joint sign lists have equal eigenspace dimensions. Products of $X$ checks and products of $Z$ checks cannot have an additional mixed dependence since both Pauli labels must vanish separately. The product of any independent chosen check projectors has trace $2^{n_{\rm q}-r}$ where $n_{\rm q}$ counts plaquette qubits and $r$ counts independent checks. In the expansion only the identity contributes. This proves both the absence of extra restrictions and the constant multiplicity. In particular the weight of a sign list in the Gibbs law is just its Boltzmann weight times a common factor.

Condition on all switches and all check signs off the top slice. By (1)–(2) each top sign has a field in $[1/2,3/2]$. Indeed it appears beyond its bare term only as $S'$ in the factor directly below. This remains true for the six-dimensional coupling. The two types of top syndromes are subject only to the separate boundary constraints described above. For a **specified** removable subset of $m$ negative checks, erasing it therefore improves the weight by at least $e^{\beta_f m}$. More precisely, if the subset is a boundary, toggling it on the event that it is entirely negative is an injection into allowed lists. Thus the probability of this event is at most $e^{-\beta_f m}$, uniformly in the conditioning.

Set $r=\lfloor L/128\rfloor$ and take $L$ large enough that $r\ge1$. Components use edge incidence at a common vertex. An edge set with zero boundary at the vertices is even at each vertex. A connected component of length $m$ admits an Euler tour, so there are at most $L^4\,8^m$ such sets. A component with nonzero torus homology has length at least $L$. Put
$$
q=8e^{-4}<1,\qquad b_L=L^4 q^r/(1-q).
$$
For one check type the probability of any homologically trivial component of length at least $r$ is at most $b_L$ by the injection and a union bound. A single winding component may not be removable. Instead take **all** components of nonzero homology. Their union is a boundary because the entire syndrome is a boundary and all omitted components are boundaries. If this collection is nonempty, sum over all possible ordered lists of disjoint such components with removable union. The bound for $s$ components is at most $b_L^s$, by the same injection for their union and the count above. Overcounting causes no problem. Hence for both types together the probability of a component of length at least $r$ is at most
$$
\xi_L=2\left(b_L+\frac{b_L}{1-b_L}\right)
\quad (b_L<1).
\tag{6}
$$
This is exponentially small as $L$ increases. Neither independence of the individual check signs nor absence of winding components was assumed.

### Local dressing of the four membranes

Use the $Z$ product on a primal coordinate two-torus parallel to directions 1 and 2, and its translate by $\lfloor L/2\rfloor$ in direction 3. Use the $X$ product on primal plaquettes dual to a dual coordinate two-torus parallel to directions 3 and 4, and a translate of it by $\lfloor L/2\rfloor$ in direction 1. Each primal and dual member meet in one plaquette label. Every bare membrane commutes with all checks, and every opposite-type pair anticommutes.

For a component of fewer than $r$ edges choose a filling by plaquettes in a small coordinate box containing it, using the same deterministic rule for all observers. For example choose the lexicographically first vertex, lift the connected component from that vertex to the lattice, take its coordinate bounding box and use the first binary solution in the box. The lift is consistent since no cycle winds. Such a filling exists since the cubical box is contractible. Its vertices are within sup distance $r$ of the chosen vertex and the entire component is within this distance as well. Make this choice separately on the primal and dual lattices. Ignore larger components.

Dress a primal $Z$ membrane by multiplying it by the sign $(-1)$ to the parity of its intersections with the chosen **dual** fillings. Similarly dress an $X$ membrane with the parity from the **primal** fillings. This is a function of commuting check operators. It can be defined for every syndrome including the bad event. The function for one membrane only needs checks within sup distance $5r+10$ of it. Indeed any contributing small component has a vertex within $r+2$ of the membrane because of the chosen box. Starting at such vertices and exploring up to $r$ edges, including incident edges to certify termination, detects every contributing small component and rejects larger ones. The bound also covers the finite check supports and offsets from dual cells. The definition is a support statement, with no efficiency requirement for computing an observable.

Call the resulting Hermitian involutions $Z_1,Z_2,X_1,X_2$. They preserve all the bare commutation signs since their dressing functions commute with every membrane and one another. Same-type supports are separated by at least $L/3$ for sufficiently large $L$, even in the ambient lattice. On the good event, the union of all chosen dual fillings has boundary the entire dual syndrome. The two bare primal membranes differ by the boundary of a three-chain $C$, so their product is the product of $B_c$ for $c\in C$. Its sign on that syndrome is the intersection parity of $C$ with the dual syndrome. By the chain intersection identity modulo two this is also the intersection parity of $\partial C$ with the dual fillings, precisely the product of the dressing signs. Thus $Z_1 Z_2=+1$ in that sector. The dual argument gives $X_1 X_2=+1$. Consequently the Gibbs state satisfies
$$
\langle Z_1 Z_2\rangle,\ \langle X_1 X_2\rangle\ \ge 1-2\xi_L.
\tag{7}
$$
This supplies the local correction and probability estimate required for the thickened membrane argument of [Hastings, equations (9)–(10)](https://arxiv.org/abs/1106.6026), here for a surface experiencing nonconstant conditional fields.

## 5. A test against every allowed preparation

Write $R$ for circuit depth times maximum gate diameter. Condition on one product-basis input of the classical mixture, including all ancillas. A pulled-back local observable has support in the $R$-neighborhood of its original support, by enlarging it layer by layer. Discarding ancillas is accounted for by tensoring observables with identities. When $2R<L/3$ the two members of either same-type pair have disjoint backward supports. On each input component the expectation of their product therefore factors. This does not require the **classical** inputs to be uncorrelated before conditioning.

Let $x_i,z_i$ denote the single-membrane expectations on this component. Since $X_i,Z_i$ are anticommuting Hermitian involutions, $x_i^2+z_i^2\le1$ by testing $x_iX_i+z_i Z_i$ and squaring it. Consequently
$$
\langle X_1X_2+Z_1Z_2\rangle=x_1x_2+z_1z_2\le1 .
$$
The effect $F_u=(2I+X_1X_2+Z_1Z_2)/4$ lies between zero and identity. It passes with probability at most $3/4$ on every component, hence also on every mixture. By (7) it passes with probability at least $1-\xi_L$ on the thermal state. The variational formula for trace distance $T=\tfrac12\|\cdot\|_1$ proves the five-dimensional bound $T\ge1/4-\xi_L$.

In six dimensions take $k=\lfloor L/(2\lceil R\rceil+1)\rfloor$ equally spaced up to rounding, or use the slices at multiples of $2\lceil R\rceil+1$ starting at zero and stopping after $k$ choices. Their separations in the periodic direction exceed $2R$. Conditional on a product input, the backward supports of the $k$ effects are disjoint, so the joint pass probability is at most $(3/4)^k$. This persists under arbitrary classical mixtures. On the target the effects commute, and the expectation of their product is at least $1-k\xi_L$ by the union bound for commuting effects. No factorization of the target state is used. Thus
$$
T\ \ge\ 1-k\xi_L-(3/4)^k\ \longrightarrow\ 1
\qquad\text{whenever }R/L\to0 .
\tag{8}
$$
The witness is allowed to be a global measurement because the approximation in the question is in global trace distance. Restricting that distance to fixed-size local observations would change the conclusion.

## 6. The literal entropy pole and a finite-site variant

If every site has the same dimension $q>1$, then $p(0)=\log q$. For a uniformly bounded interaction per site, $|p(\beta)-\log q|\le c|\beta|$ near zero by comparison with the zero Hamiltonian. The literal limit $-p(\beta)/\beta$ therefore has a nonremovable pole. If the card is read as requiring identical nontrivial spins **and** analyticity of that literal expression at zero, the premise is empty. This is why Section 1 states the conventional normalization explicitly. For the identical-spin construction,
$$
-\frac{p(\beta)}{\beta}=-\frac{14\log2}{\beta}
 -\frac{p(\beta)-14\log2}{\beta}.
$$
The second term extends analytically by Section 3. There is no singularity at a finite positive temperature on the specified cooling path.

If the requirement of a finite-dimensional spin at each site allows one-dimensional factors, here is also a literal zero-density example. In a five-dimensional cylinder put just the bare four-dimensional toric Hamiltonian $-\sum_\alpha S_\alpha$ on its top slice and a one-dimensional Hilbert space at every other site. There are six qubits per active site. For each fixed real $\beta\ne0$,
$$
\left|-\frac{\log Z_L(\beta)}{\beta L^5}\right|
\le \frac{6\log2+8|\beta|}{|\beta|L}.
$$
The limiting free-energy density is identically zero and extends analytically through zero. The limit is taken first at fixed nonzero $\beta$ since the displayed finite-size quotient is undefined at zero. Equations (6)–(7) apply with all surface fields one, and Section 5 includes the possibility of arbitrary ancillas on the inactive sites. The trace-distance obstruction persists. If even the finite-size quotient is required to have a numerical value at $\beta=0$ without taking a limit, the formula as written contains division by zero.

The principal construction in (1) uses neither inactive sites nor vanishing spin density. It shows that changing to the physically usual pressure removes the normalization issue but leaves a genuine obstruction for systems with a free surface. An inference from bulk analyticity alone to vanishing global preparation error is therefore unavailable for the lattice families specified here.
