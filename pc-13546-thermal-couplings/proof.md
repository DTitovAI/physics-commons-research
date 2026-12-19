# Learning thermal Pauli couplings on arbitrary bounded-degree interaction graphs

Denis Titov · Independent researcher · PC-13546

## 1. Result

Fix a known $\beta>0$, weight bound $k$ and intersection degree bound $d$. Let $H=\sum_j h_j P_j$ on $n$ qubits, with a known dictionary of distinct nonidentity tensor Paulis (standard phase), $|h_j|\le1$, weight at most $k$, each meeting at most $d$ others. Given independent copies of its Gibbs state, all the coefficients can be learned with maximum error at most $\epsilon$ and failure probability at most $\delta$ using

$$
 O_{\beta,k,d}(\epsilon^{-2}\log(2n/\delta))\quad\text{copies},\qquad
 O_{\beta,k,d}(n\epsilon^{-2}\log(2n/\delta)\operatorname{polylog}(2n/\epsilon))
 \quad\text{total processing}.
$$

Here $0<\epsilon,\delta<1$. We count ordinary quantum gates with unrestricted connectivity, ancillary qubits and classical work, with indices stored in words. When the list is empty simply return the empty vector. Each measurement uses one copy. No physical evolution oracle is supplied. The algorithm may use adaptive quantum circuits within a copy. As usual the fixed numerical parameter is available to the needed precision. Section 6 treats the precision convention. The constants can be extremely large.

The issue raised by [Chen, Anshu and Nguyen](https://arxiv.org/abs/2504.02706) (Sections I.C and IV.D–E, including Remark IV.3) is that the region needed for a high-accuracy local test can have enormous volume on an expander. The lattice result of [Yang](https://arxiv.org/abs/2611.01520) also uses geometry. We use stationarity and the Kubo-Martin-Schwinger (KMS) condition. Two separate estimates will be needed. A compactness argument gives a uniform **linear** resolution scale for a finite family of filtered probes. A path expansion lets us measure their very small distant corrections with very small variance. The support of a probe and the support of a circuit for estimating its value are different.

## 2. The tests

Use $\alpha_t^K A=e^{itK}Ae^{-itK}$, $\partial_K A=i[K,A]$, $g(z)=\pi^{-1/2}e^{-z^2}$. Write $\omega$ for the unknown state, kept fixed even when varying a trial interaction $K$. Use local tensor Paulis $A,B$ (including identity) and rational $c$. Define

$$
 S_K(A)=\omega(\partial_K A),\qquad
 R_K(A,B,c)=\int_{\mathbb R}\!\left[g(t-c)\omega((\alpha_t^K A)B)
 -g(t-c-i\beta)\omega(B\alpha_t^K A)\right]dt. \tag{1}
$$

These vanish at $K=H$. Indeed $F(t)=\omega(B\alpha_t^H A)$ satisfies $F(t+i\beta)=\omega((\alpha_t^H A)B)$ by cyclicity. Shift the integration contour in the first integral. Only real-time dynamics enters (1), and the absolute value of the shifted kernel is $e^{\beta^2}g(t-c)$.

We will also use (1) on a rooted local limit, always restricting to the component of a marked term. There are at most $d+1$ strings incident on a qubit, hence at most $(d+1)n$ strings in total. Use the norm completion of the union of finite tensor matrix algebras on the component. Finite marginals that are consistent give a state there by continuity.

**Locality facts.** The estimates and algorithms proving these facts are given in [the technical supplement](measurement.md), Sections 1–3. For interactions with uniformly bounded coefficients the real-time dynamics exists on this algebra as a strongly continuous group of isometric automorphisms. On a local observable its generator is the finite sum of overlapping commutators. For each fixed local test $T$ in (1), both $T_K$ and its directional derivative $D T_K[V]$ with $\|v\|_\infty\le2$ are approximable uniformly by retaining only a finite neighborhood of the probe. Errors decay faster than any exponential in its radius. In particular, on fixed probes the derivative is uniformly bounded. If $V$ vanishes in the retained neighborhood its derivative contribution is bounded by the derivative tail. All statements hold for arbitrary states, even at phase coexistence.

## 3. Uniqueness from the filtered identities

Suppose $R_K=0$ on the probes. Then it vanishes for all real centers and all observables in the algebra by density, bilinearity and integrability.

We will deconvolve Gaussians several times. Convolution of a bounded continuous function with the real Gaussian extends to an entire function bounded on each horizontal strip. Vanishing on a shifted real line implies vanishing on the real line by analytic continuation. Real Gaussian convolution is injective, also in several dimensions. In the distributional Fourier transform the multiplier is a nowhere-zero Gaussian. Test locally with compactly supported smooth functions divided by this multiplier. This needs no unbounded global inverse estimate.

First the state separates observables in the following sense. The closed left ideal
$L=\{C:\omega(XC)=0\ \text{for every }X\}$ is zero. For $C\in L$ the first term of (1) with $B=C$ vanishes identically. Deconvolution yields $\omega(CX)=0$ for all $X$. Apply this conclusion to $YC\in L$ to get $\omega(YCX)=0$ for all $Y,X$. Thus $L$ is two-sided. For completeness, any nonzero closed two-sided ideal contains a norm-one positive element $D$ by taking a multiple of $C^*C$. Approximate it within $1/4$ by a local self-adjoint matrix. Its top eigenvalue exceeds $3/4$ (or use a strictly smaller approximation error). Compression of $D$ to the corresponding local rank-one corner is invertible in the corner by the Neumann series. Hence the ideal contains its unit projection, and conjugation and summation in the local matrix algebra give the identity. This contradicts normalization for $L$.

Now let $U,V$ be two strongly continuous automorphism groups satisfying the same $R=0$ tests with the same state and $\beta$. For arbitrary $A,B$ put
$$
 F(s,t)=\omega((U_s B)(V_t A)),\qquad
 G(s,t)=\omega((V_t A)(U_s B)).
$$
Smooth in both variables by $g$ to get entire $f,g_2$, respectively. Applying (1) to the second time variable, then separately to the first, gives
$$
 g_2(s,t)=f(s,t+i\beta),\qquad
 f(s,t)=g_2(s+i\beta,t).
$$
The relations first hold for real centers and then everywhere by the one-variable identity theorem in each coordinate. Thus $z\mapsto f(s+z,t+z)$ has period $i\beta$. It is bounded on the fundamental strip since the original functions are bounded. By Liouville it is constant. Real diagonal translations commute with convolution, so $F$ itself is invariant under them. Setting one observable equal to the identity gives invariance of the state. Consequently
$$
 \omega(B V_t A)=\omega((U_{-t}B)A)=\omega(B U_t A).
$$
The separation property gives $U=V$. This argument also applies if one group is obtained from the other by conjugation with a state-preserving automorphism, since (1) then holds after applying the inverse automorphism to both probes.

## 4. Excluding an invisible tangent

Suppose the state satisfies (1) at $H$ and all the derivatives in a bounded real interaction direction $V$ vanish. From the derivatives of $S$ we obtain $\omega(\partial_V X)=0$ on every local observable. It follows that $\alpha^V$ preserves the state. Indeed a finite-volume evolve of a local observable remains local. Its full $V$-commutator differs from its finite-volume commutator by a boundary error tending uniformly to zero on compact time intervals, as shown in the supplement. Integrate in time and pass to the limit.

Conjugating $\alpha^H$ by each $\alpha_s^V$ and using Section 3 now shows that the groups commute. The real-time derivative along $V$ on local $A$ is therefore
$$
 D(\alpha_t^H A)[V]=t\alpha_t^H(\partial_V A).
$$
The supplement proves passage from finite-volume Duhamel differentiation here. Apply the vanishing derivative of $R$ and use $X=\partial_V A$ in (1). With $G(t)=\omega((\alpha_t^H X)B)$ and $F(t)=\omega(B\alpha_t^H X)$ we have
$$
 0=\int t\,[g(t-c)G(t)-g(t-c-i\beta)F(t)]dt
   =-i\beta\int g(t-c-i\beta)F(t)dt. \tag{2}
$$
For the second equality, subtract $c$ times (1) and half its derivative with respect to $c$. The test for $X$ holds at every center by linearity and continuity. Deconvolution and separation imply $\partial_V A=0$ for all local $A$ since $\beta>0$.

This forces every $v_j=0$. Take a single-qubit Pauli anticommuting with $P_j$ on its support. Distinct anticommuting strings multiplied by this same probe remain linearly independent. The same coefficient argument applies to equality of two generators in Section 3.

## 5. Finite resolution lemma

Root the intersection graph at any listed term $e$. Family $q$ uses all Pauli probes supported on qubits of terms at distance at most $q$, and centers $p/l$ with $|p|\le q$, $1\le l\le q$. Add the stationarity tests. Families have bounded size for each $q$.

**Claim.** Some fixed $q$ and $\gamma>0$ work uniformly over all finite instances. If $K=H+aV$, $0<a\le1$, $\|v\|_\infty\le 2$, $|v_e|\ge1/2$, and $H,K$ obey the coefficient box, then some test in family $q$ has $|T_K|\ge a\gamma$ in the true state.

If this fails, take a sequence with $q\to\infty$ and all normalized residuals tending to zero. Pass to a subsequence with stable finite rooted incidence balls, including the Pauli labels at each incidence. There are finitely many isomorphism types at each radius. Use consistent identifications along a diagonal subsequence and compactness of the coefficient intervals, $a$ and all finite marginal state spaces. This gives a finite or countably infinite component and a state. No decay of correlations is asserted.

Each fixed test at the limiting $H$ vanishes by locality. For normalized differences use the identity
$$
 \frac{T_{H+aV}-T_H}{a}=\int_0^1 D T_{H+uaV}[V]\,du. \tag{3}
$$
The uniform derivative tails allow passage to the limit even as $a\downarrow0$. At positive limiting $a$, the two limiting dynamics satisfy (1), so Section 3 gives identical generators. At zero limiting $a$, Section 4 applies. Either conclusion contradicts $|v_e|\ge1/2$. This proves the claim.

### How to obtain constants

For fixed parameters one can take rational lower bounds and integer radii as constants. There is also a terminating search. For each $q$ choose a common truncation radius so both true tests and (3) change by less than $2^{-q-4}$ for family $q$, using the supplement. Enumerate all possible rooted incidence balls big enough for these truncations, including their qubits. It suffices to use finite connected dictionaries within the degree and weight bounds truncated at the chosen distance, allowing free boundaries. Include all truncated true instances. Impose the closed coefficient and direction constraints above, allow $0\le a\le1$, and allow any density matrix on the ball. Ask whether all truncated $T_H$ and all truncated integrals (3) have modulus at most $2^{-q}$. These outer tests deliberately forget global realizability.

Some $q$ has an empty feasible set. Otherwise take feasible witnesses as $q$ increases, use their actual finite dynamics and the tail bounds, and repeat the same limiting contradiction. Emptiness for this compact finite system is semidecidable. Cover the bounded real matrix and coefficient coordinates by finer rational boxes. Exclude boxes by strict violations using outward interval enclosures (positivity can use all principal minors). For (3) use the derivative integral, including at zero. Cut off Gaussian tails uniformly, then use finite matrix series with remainder bounds and quadrature on compact sets. At fixed ball size these enclosures converge uniformly, for instance by norm bounds on the matrix power series and its derivatives. An empty compact system has a strictly positive minimum maximum violation. Dovetail these searches over $q$ so a feasible system cannot stall the search. The first certified empty system gives $\gamma=2^{-q-1}$ by (3). All of this preprocessing depends only on the fixed parameters.

## 6. Learning

Start with the zero vector, known to accuracy $\eta=1$. Suppose the current vector $h^0$ in the coefficient box is accurate to $\eta$. Run the following for all roots using this same old vector. The goal is accuracy $\eta/2$.

* Around the fixed test family retain a fixed larger ball, with derivative tail at most $\gamma/16$ for unit directions vanishing there. On that ball enumerate a grid in the box intersected with the coordinate intervals $h^0_j\pm\eta$, including endpoints, of mesh at most $\rho\eta$. Outside the ball leave the old coefficients unchanged. Choose fixed dyadic $\rho$ so that the uniform derivative bound times $\rho$ is at most $\gamma/16$. The list size is constant. All candidates are within $2\eta$ of $H$.
* One candidate has every residual at most $\gamma\eta/8$. Apply the segment derivative formula to the inner grid error and the outer error separately. Every candidate whose root error is at least $\eta/2$ has some residual at least $\gamma\eta$ by Section 5.
* Estimate all the complex residuals within $\gamma\eta/8$. Minimize the maximum estimated modulus and retain only the winning root coordinate. The two classes above remain separated even with an additional $\gamma\eta/8$ selection error. Use fresh copies in the next stage.

For $J=\lceil\log_2(1/\epsilon)\rceil$ stages, number them $j=0,\ldots,J-1$ with $\eta=2^{-j}$ and allocate failure probability $\delta 2^{j-J}$. The supplement proves conditional stage costs at failure probability $p$ of $O(\eta^{-2}\log(2n/p))$ copies and $O(n\eta^{-2}\log(2n/p)\operatorname{polylog}(2n/\eta))$ total work. Conditional on earlier success the grid argument applies and the union bound suffices. Sum the geometric series using $\sum_{l\ge1} l4^{-l}<\infty$. This proves Section 1.

The usual fixed-temperature real parameter convention allows the elementary functions of $\beta$ to be evaluated to $L$ bits in polynomial time in $L$ (or $\beta$ is supplied to that accuracy). Only $O_{\beta,k,d}(\log(2n/\epsilon))$ bits are needed in the stages. For an arbitrary fixed real given by an approximation oracle, reading that many bits suffices after fixed preprocessing. The result provides no bound of practical size as a function of $\beta,k,d$. It concerns the copy and processing question as posed, without a restriction to single-qubit measurements or a temperature-uniform efficiency claim.
