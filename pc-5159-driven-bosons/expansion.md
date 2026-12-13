# Finite local energy construction for two periodic maps

Shared appendix for PC-5159 and PC-5592. It proves the algebraic and analytic truncation estimates used in each application. Frequencies and times are in fixed units. The argument uses only finite Taylor remainders. Formal series specify which coefficients cancel.

## 1. Coefficients

Let $L_A O=i[A,O]$ for bosons, and $L_A O=\{O,A\}$ for rotors. In either case $[L_A,L_B]=L_{[A,B]_L}$ with $[A,B]_L=L_A B$. Use the free letters corresponding to the following **global sums** before expanding them over sites:

* For bosons the one-period pullback $\mathcal P$ has letters $L_D,L_K$ with scalar weights $1,-j(Tv)$, $0\le v\le1$. The ordered integral places earlier letters to the left.
* For rotors, $\mathcal P=\exp(TL_D)\exp(TL_V)$ for free drift then potential kick. Equivalently use successive constant letters on intervals of unit length, with evolution scaled by $T$.

Write the formal logarithm of this ordered exponential as $\sum_{l\ge1}T^l W_l$. If $M$ bounds the integral of the sum of absolute scalar weights, the sum of absolute word coefficients at degree $l$ in the exponential is at most $M^l/l!$. In $\log(1+X)$ summing over compositions of $l$ therefore bounds the corresponding sum in $W_l$ by $(2\max(1,M))^l$.

Replace every word $a_1\cdots a_l$ of $W_l$ by the left-nested bracket $[\cdots[[a_1,a_2],a_3],\ldots,a_l]/l$ and evaluate on Hamiltonians with the bracket just defined, leaving a single letter unchanged. Call the answer $H_{l-1}$. This prescription yields
$$
 \log\mathcal P=T L_{\sum_{r\ge0} T^r H_r},\qquad H_0=\text{period-average energy}. \tag{A}
$$
For completeness, use the coproduct $\Delta a=a\otimes1+1\otimes a$ extended multiplicatively. The ordered exponential is group-like by the product rule for its differential equation, so its logarithm is primitive because the two tensor factors commute. For a word, let $S$ reverse it and multiply by $(-1)^{\mathrm{length}}$, and let $Y$ multiply by length. The map $D_*(w)=\mathrm{mult}(S\otimes Y)\Delta w$ sends a letter to itself and $wa$ to $[D_*(w),a]$ for nonempty $w$: expand the last coproduct, using $\mathrm{mult}(S\otimes 1_{\rm map})\Delta w=0$ for a nonempty word, which follows by the same last-letter induction. On a primitive homogeneous element $D_*$ multiplies by its degree. This proves the replacement rule.

The full formal energy commutes with itself under the bracket, so its pullback equals itself. Thus for $H^{[m]}=\sum_{r=0}^m T^r H_r$ the coefficients of $(\mathcal P-1)H^{[m]}$ through degree $m+1$ vanish. The unused tail of the energy starts at degree $m+1$ and the difference map adds at least one degree. Every bracket is supported on connected clusters, of diameter at most the number of letters. For the cosine drive $\mathcal P(-T)=\mathcal P(T)^{-1}$ formally by time reversal of the schedule, so odd $H_r$ vanish. For the rotor $H_1=L_D V/2$ by multiplying the two exponentials.

## 2. Growth of nested brackets

Assume the moment estimates in the respective proofs with $B\ge1$, $E\ge1$, up to order $m+4$. The following bounds hold in expectation divided by $L$, including at the intermediate states used below. With $k$ brackets ($k+1$ letters), $k\ge1$, set
$$
 u_k=k-1 \quad\text{for bosons},\qquad
 u_k=\max(k-2,0)\quad\text{for rotors}.
$$
For any iterated adjoint on one letter, the absolute value is bounded by
$$
 E(C k^4)^k B^{u_k}. \tag{B}
$$
The same estimate covers $H_k$ by enlargement of $C$. In both applications the bracket chain can indeed be read from a single innermost letter outward, by antisymmetry.

For bosons expand $D$ into on-site words of four fields, $K$ into two-field words. Use the canonical commutation relations and the product rule without normal ordering. Each commutator term uses one scalar field commutator and deletes the two participating fields. A nonzero chain contains a hopping, so it ends with at most $2(k+1)$ fields. At each step each old field can select at most a fixed number of new incident monomials and positions. The coefficient sum for a fixed anchor is bounded by $C^{k+1}(k+1)!$. An individual word is a partial shift of the occupation configuration. Its amplitude is bounded by $(2k+3+\max_i n_i)^{k+1}$ over the sites of that word. Split the density matrix entry between the input and output diagonals, adding $2k+2$ to the shift if necessary. The shift $s_{k+1}$ in the moment estimate can absorb this. To sum over anchors, each site lies within distance $k+1$ of at most $C(k+2)^d$ possible anchors. A maximum to a positive power is bounded by the sum of those powers. Hence the averaged moment of order $k+1$ suffices. Its bound $(C(k+1)^3)^{k+1} E B^{k-1}$ times the factorial and polynomial factors gives (B), absorbing fixed powers of $k$ into $C^k$.

For rotors expand into $p^\alpha e^{i h\cdot\theta}$. Bracketing with $D$ raises the total momentum degree by one and costs at most $\|h\|_1/I$ in coefficient sum. Bracketing with $V$ lowers it by one, adds at most two to $\|h\|_1$, and costs at most $C|\alpha|$. A surviving chain contains $V$, hence has momentum degree at most $k$. This again costs at most $C^{k+1}(k+1)!$ per anchor. The averaged moment through degree $k$ gives (B), including $k=1,2$ by the second moment. Multiplicities of anchors cost only a polynomial as above.

## 3. Finite remainder

For each $T^r H_r$ expand the actual pullback to order $m+1-r$ by integrating the evolution equation for observables. The next integral has $m+2-r$ letters acting on $H_r$ and the exact pullback up to the earliest of those times on the left. Its scalar coefficient mass, apart from $T^{m+2}$, is bounded by $\max(1,M)^{m+2-r}$, times the coefficient mass for $H_r$. Expectations thus use the actual state within the current period. Iteration of the observable equation is valid on the finite canonical sector and, for the classical polynomial observables, by finite Gaussian moments and bounded kicks. By the cancellations after (A), (B) gives, with $k=m+2$,
$$
 \frac{|\langle(\mathcal P-1)H^{[m]}\rangle|}{L T}
 \le E\,T^{k-1}(C k^4)^k B^{u_k}. \tag{C}
$$
Here the $m+1$ terms have been absorbed in $C^k$. Since $u_k\le k-1$, $T=2\pi/\omega$, $Z=\omega/B$ and $m=\lfloor Z^{1/6}\rfloor$, the right side is at most $E e^{-c Z^{1/6}\log Z}$ for large $Z$. Indeed it is bounded by $E Z(C' k^4/Z)^k$, with $k=O(Z^{1/6})$. In the quantum application $\omega=\Omega$.

For endpoint terms $r\ge2$, factor out $T^2 B$ for bosons or $T^2$ for rotors. By (B) the remaining sum divided by $E$ is at most
$$
 \sum_{r=2}^m (C r^4)^2(C T B r^4)^{r-2}\le C'
$$
since $C T B m^4\le1/2$ for large $Z$. Thus the energy correction begins at order $T^2 B$ for bosons. For rotors only $T H_1$ remains to be handled separately. No operator-norm smallness of the Hamiltonian on the entire lattice, nor convergence of its logarithm, is used.
