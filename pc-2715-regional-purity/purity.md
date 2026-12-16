# A regional purity bound through the entire evolution

## Statement

Take sites $1,\ldots,L$ with the two-site controls of [PC-2715](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2715). Rescale time by the fixed positive pair strength, so it is one. Bounded measurable controls suffice. Write $2<\alpha<5/2$, $u=\delta^2\in(0,1]$, and $\tau$ for normalized trace, on the system specified by the argument. Schatten norms below use this trace. Use relative density $D=2^L\rho$, and let $D_I$ be normalized partial trace onto an interval, extended by identities when needed. Put

$$
 F_I=\tau D_I^2=2^{|I|}\operatorname{Tr}\rho_I^2
$$

for physical intervals. At time zero one site may have arbitrary input independent of the product bath with one-site states $(1+\delta Z)/2$. For every physical interval and every time,

$$
 \log F_I(t)\ \le\ 2u|I|+C\log(2L/u)+ C_\alpha t\,u^{\alpha-3/2}. \tag{P}
$$

Constants here and below are independent of controls. The proof works whenever the initial summed quantity below has the stated bound. No spectrum of a proper interval is assumed conserved.

## 1. Interval averaging

Include every finite nonempty interval of integers meeting the chain. Its formal length counts any padding, its marginal uses the intersection with the chain. Give it weight $w_I=e^{-2u|I|}$. A formal interval missing the chain or empty has relative density and purity one. Put $S=\sum_I w_I F_I$ over the indicated nonempty intervals meeting the chain.

Initially $F_I\le 2 e^{u|I|}$, hence $S(0)\le2\sum_{k\ge1}(L+k)e^{-uk}\le C(L/u+u^{-2})$. At fixed $L$ the sums and time differentiations are justified by grouping identical physical intersections, of which there are finitely many.

Write $I^+$ for extension by $h$ sites at the right, $I^-$ for shortening by $h$ there (possibly to empty). Expansion is injective on formal intervals, its inverse giving all the included shortened intervals. Thus

$$
 \sum_I w_I F_{I^+}\le e^{2uh} S,\qquad
 \sum_I w_I F_{I^-}\ge e^{-2uh} S. \tag{1}
$$

In particular these hold at the two physical endpoints without extra multiplicities. All statements also hold on the left. Normalized partial trace with identity extension is an orthogonal projection in the trace inner product. In particular $\|D_B-D_A\|_2^2=F_B-F_A$ for nested $A\subset B$.

Only terms crossing a side contribute to the derivative of $F_I$. A term within $I$ gives a commutator with $D_I$ of zero trace against $D_I$. Terms outside commute with $D_I$. Absorb all identity and single-site Pauli components into scalar and local controls. Group crossing pairs by side, dyadic distance $s\le|i-j|<2s$, and ordered nonidentity Pauli labels (inside, outside). Consider the right side and one such group $V$. Set $h=2s$. There are at most $2s$ candidates on either side and each coefficient is real of modulus at most $s^{-\alpha}$, by normalized trace duality. This group's derivative contribution is

$$
 -2i\,\tau D [D_I,V]. \tag{2}
$$

## 2. The shorter distances, $us\le 1$

Put $A=D_I-D_{I^-}$. We have $[D_I,V]=[A,V]$ by disjoint support. Also $\tau D_I[D_I,V]=0$ and the commutator is supported on $I^+$. In (2) we may therefore replace $D$ by $D_{I^+}-D_I$. Write $V=\sum_{j\ {\rm outside}} X_j P_j$, where $P_j$ is an exterior Pauli and $X_j$ the sum of the corresponding interior Paulis with their coefficients. Orthogonality at distinct exterior sites gives

$$
 \|[A,V]\|_2^2=\sum_j\|[A,X_j]\|_2^2
 \le C s^{3-2\alpha}\|A\|_2^2 .
$$

Here $\|X_j\|_{\rm op}\le 2s^{1-\alpha}$. By two Cauchy–Schwarz inequalities, first for trace and then across intervals, (1) bounds the weighted sum of absolute contributions by

$$
 C s^{3/2-\alpha} S
 \sqrt{(1-e^{-4us})(e^{4us}-1)}
 \le C u s^{5/2-\alpha} S . \tag{3}
$$

This step uses both marginal differences. Retaining just one would lose a square root.

## 3. The longer distances, $us>1$

Now group the very same terms by inside site, $V=\sum_i P_i Y_i$ with exterior
$Y_i=\sum_j c_{ij} P_j$. Put $B=I^+\setminus I$ (physical sites only). For each inside site the two terms of (2) are conjugate before subtraction. Positivity of the state and trace Cauchy–Schwarz give

$$
 |\tau D D_I Y_i P_i|^2
 \le (\tau D D_I Y_i^2)(\tau D P_i D_I P_i)
 \le (\tau D D_I Y_i^2) F_I. \tag{4}
$$

Indeed use $D_I^{1/2}Y_i$ and $D_I^{1/2}P_i$ in the inner product with weight $D$. The second factor only uses the marginal onto $I$, and conjugation preserves its 2-norm.

On $B$ define $f=\tau_I(D_{I^+}D_I)/F_I$, with $\tau_I$ tracing out the physical part of $I$. It is positive because the factor $D_I$ may be split on the two sides inside that trace. It has normalized trace one. For every matrix $Z$ on $B$,

$$
 |\tau_B fZ| \le \|D_{I^+}\|_2\,\|D_I Z\|_2/F_I
 = \sqrt{F_{I^+}/F_I}\,\|Z\|_2.
$$

Consequently $\|f\|_2\le\sqrt{F_{I^+}/F_I}$. This is a bound on an auxiliary tilted density, and it uses no commutation of $D$ with its marginal.

In normalized trace the summands of $Y_i$ are independent signed coefficients. Set $v=\sum_j c_{ij}^2\le2s^{1-2\alpha}$. For $v>0$, the product of coshes is bounded by $e^{v\theta^2/2}$ at real argument $\theta$. Optimizing the exponential tail bound, then using trace Cauchy–Schwarz on the tail projection, gives

$$
 \tau_B f\,{\bf1}_{Y_i^2>z}
 \le\min(1,\sqrt{2F_{I^+}/F_I}\, e^{-z/(4v)}).
$$

Integration on $z\ge0$ yields $\tau_B fY_i^2\le C v(1+\log(F_{I^+}/F_I))$ (trivial if $v=0$). This bounds the first factor in (4) after multiplication by $F_I$. Sum over the at most $2s$ inside sites. Finally average with probability weights $w_I F_I/S$. Jensen for the logarithm and (1) bound the average of $\log(F_{I^+}/F_I)$ by $4us$. Concavity of the square root now bounds the weighted absolute contributions by

$$
 C s^{3/2-\alpha} S\sqrt{1+4us}
 \le C \sqrt u\,s^{2-\alpha} S . \tag{5}
$$

## 4. Integration

The dyadic sum of (3) converges towards the crossover from below since $5/2-\alpha>0$. The sum of (5) converges towards it from above since $2-\alpha<0$. Both are bounded by $C_\alpha u^{\alpha-3/2} S$, including both sides and the nine choices of labels. Thus $S'\le C_\alpha u^{\alpha-3/2}S$ almost everywhere. Integrating and using $e^{-2u|I|}F_I\le S$ proves (P).
