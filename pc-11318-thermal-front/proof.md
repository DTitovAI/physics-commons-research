# From thermal commutator tails to the entropy velocity of an individual quench

## 1. Result

Consider an infinite translation-invariant spin chain with fixed site dimension $d$, bounded finite-range time-independent interaction and equilibrium state $\rho$ at fixed $0\le\beta<\infty$. Assume positive equilibrium entropy density $s$. Use natural logarithms, $U(t)=e^{-itH}$, and open intervals for finite-volume approximations. The argument also works with no reflection symmetry by taking both directions in the following test.

Use a fixed unitary Weyl basis on each site, including the identity. Define
$$
 C_\pm(m,t)=\sum_{P,Q}\rho\!\left([P_0,U(t)^\dagger Q_{\pm m}U(t)]^\dagger
                                [P_0,U(t)^\dagger Q_{\pm m}U(t)]\right),
 \qquad
 D(r,t)=\sum_{m>r}(m-r)(C_+(m,t)+C_-(m,t)).                         \tag{1}
$$
These are positive thermal squares. A different fixed spanning family, for instance a Hermitian one, gives equivalent estimates up to a constant by linear expansion and Cauchy–Schwarz. All real-time expressions on the infinite chain mean the thermodynamic limit at fixed time.

Let the initial state be pure with a uniform interval entropy bound. Assume its evolved restrictions to every fixed finite interval tend in trace norm to the corresponding Gibbs restrictions, uniformly in the position of the interval. Translation-invariant quenches need only convergence at the origin. No rate of thermalization is needed. Write $S_T(I)$ for the quench entropy at time $T$ and
$$
 g(T)=\limsup_{\ell\to\infty}\ \sup_{|I|=\ell} S_T(I),
$$
with the supremum over intervals. For any $v\ge0$ the implication is
$$
 D(\lceil v t\rceil,t)\longrightarrow0
 \quad\Longrightarrow\quad
 \limsup_{T\to\infty}\frac{g(T)}{2sT}\le v.                      \tag{2}
$$
It is enough that the left limit hold along a sequence $t\to\infty$. The factor two counts the two ends. Hence the thermodynamic linear entropy velocity obeys $v_E\le v_B$ if the tail test holds at every speed strictly above the **order-one** front $v_B$. For instance this follows if, for each such $v$, the family in (1) is uniformly $o(t^{-2})$ beyond $vt$. A fixed larger Lieb–Robinson cone leaves only $O(t^2)$ weighted terms, and its exterior is exponentially summable. In particular exponential tails suffice.

This proves a conditional one-dimensional case of [PC-11318](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11318). The order-one front definition alone does not supply the hypothesis. We impose no Gibbs ensemble on the actual initial pure state. The proof first fixes the duration $t$ of one late step, then takes the waiting time $T$ to infinity, and only then increases $t$.

## 2. A swap estimate for a whole interval

Work first on a large finite chain with Gibbs density matrix $\rho_\Lambda$. Split at $0|1$ into the left and right halves $L_*,R_*$. Let $A$ be any interval in $L_*$ whose rightmost site is $-r$ or farther left. On two identical copies exchange the two copies of $A$ by $S_A$. Define
$$
 W=(U\otimes U)S_A(U^\dagger\otimes U^\dagger).
$$
Write $\|\cdot\|_\eta^2=\mathrm{Tr}\,\eta(\cdot)^\dagger(\cdot)$ for the right weighted square norm. Let $\Pi$ integrate both right halves against the tensor square of the **isolated right Gibbs state**, extending by the identity on the erased sites. It is a unital completely positive operator-norm contraction. The [variance lemma](variance.md) gives
$$
 \|W-\Pi W\|_{\rho_\Lambda^{\otimes2}}^2
 \le c\sum_{j\in R_*,Q,\alpha=1,2}
       \|[W,Q_j^{(\alpha)}]\|_{\rho_\Lambda^{\otimes2}}^2.          \tag{3}
$$
Here one uses the two copies separately, or the tensor product version of the lemma. Constants $c$ can change and do not depend on any of the lengths or times.

By stationarity, a term on the right is the squared norm of $[S_A,Z^{(\alpha)}]$ with $Z=U^\dagger Q_j U$. Subtract from $Z$ its average over $A$ against the isolated Gibbs state of $A$. The subtracted part commutes with $S_A$. In the product Gibbs state cut at the ends of $A$, multiplication by $S_A$ on either side is isometric on the doubled space. The uncut and cut weights are uniformly comparable by the variance lemma. Applying that lemma a second time to $Z$ on $A$ gives
$$
 \|W-\Pi W\|_{\rho_\Lambda^{\otimes2}}^2
 \le c\sum_{i\in A,j\in R_*}\sum_{P,Q}\|[P_i,U^\dagger Q_j U]\|_{\rho_\Lambda}^2. \tag{4}
$$
At fixed $A,t$ the right side has upper limit at most $cD(r,t)$ as the physical volume grows. Indeed at distance $m$ there are at most $m-r$ such pairs. Finite-range operator-norm locality gives a uniform summable majorant in $j$ for this limit. The reverse spatial orientation uses the other sign in (1). No time reversal of a chiral system is assumed.

## 3. A gate near a cut

Let $U_0$ be the evolution after deleting terms crossing that cut and $V=U_0^\dagger U$. For the window $P_n=[-n+1,n]$ let $V_n$ be the same relative evolution computed using just the open window. Then
$$
                         \|V-V_n\|\le c e^{-\mu(n-v_*t)}.         \tag{5}
$$
Here and below $t\ge0$, with some fixed $\mu,v_*>0$. In fact the generator of the relative evolution is the sum of the crossing terms evolved with the cut dynamics. To compare full and restricted generators, decouple the window endpoints, differentiate the interpolation in time (Duhamel's formula), and bound the commutators of those endpoint terms with the evolved crossing terms by the finite-range [Lieb–Robinson estimate, Theorem 1](https://arxiv.org/abs/math-ph/0506030). Integrating once more for the relative unitaries gives (5), increasing $v_*$ if needed. The estimate uses only boundedly many terms near each cut. With two well-separated cuts, the corresponding approximation is the product of two disjoint window gates, with the sum of the two errors.

We record two entropy consequences. For $n=\lceil at\rceil$ with $a>v_*+1$, replacing $V$ by $V_n$ in the entropy of the entire left side costs $o(1)$ as $t\to\infty$, uniformly in the state and the size of a centered open chain containing the window. To see this, enlarge the window one site at each end at a time. Successive outputs have trace distance (half the trace norm) at most $\epsilon_m=\min(1,c e^{-\mu(m-v_*t)})$ for $m\ge n$. The part of the left side outside the larger window has unchanged marginal. Apply [Winter's conditional entropy continuity bound, Lemma 2](https://arxiv.org/abs/1507.07775) with dimension $d^{m+1}$ for the affected left sites. Each cost is at most
$$
 2\epsilon_m(m+1)\log d+(1+\epsilon_m)h_2(\epsilon_m/(1+\epsilon_m)),
$$
where $h_2$ is binary entropy. The sum is $o(1)$. The same argument applies to the entropy of a long interval with two cuts. Enlarge the disjoint windows up to $\lfloor\ell/3\rfloor$, using at most $2(m+1)$ affected interval sites. At that point (5) for the full relative gate and continuity on the entire interval cost $o_{\ell\to\infty}(1)$ at fixed $t$. Factors of $U_0$ act within the interval and its complement and preserve the entropy under study. These bounds also show $g$ is bounded on compact time intervals, by choosing a fixed initial window for a bounded range of $t$ and using the initial area bound.

The second consequence concerns the thermal input. Write $L=[-n+1,0]$ and $\eta_n=V_n\rho_{P_n} V_n^\dagger$ in the thermodynamic limit. Then
$$
                         S((\eta_n)_L)\le S(\rho_L)+O(1)+o(1).   \tag{6}
$$
For proof on the finite chain let $X=L_*\setminus L$. The exact $V$ preserves the full left entropy on Gibbs input by stationarity and factorization of $U_0$. Thus the full left entropy after $V_n$ changes by $o(1)$ by the preceding argument. The entropy of $X$ does not change. The final mutual information of $X$ with $L$ is bounded above by its initial mutual information with the whole rest, since $V_n$ is confined to that rest. The latter is bounded by twice $\beta$ times the norm of the interaction across the cut at $X$, by comparing the Gibbs free energy with that of the product of the two marginals, as in [Wolf et al.](https://arxiv.org/abs/0704.3906). This proves (6) after passing to the limit. In particular (6) does not assume $V_n$ fixes the thermal state.

## 4. Recovering the earlier inside from the later inside

Put $r=\lceil vt\rceil$, $a>\max(v,v_*)+1$, $n=\lceil at\rceil$ and $A=[-n+1,-r]\subset L$. On the doubled window let
$$
 W_n=(V_n\otimes V_n) S_A(V_n^\dagger\otimes V_n^\dagger).
$$
Conjugating $W$ in (4) by the two copies of $U_0^\dagger$ commutes with the projection $\Pi$ in the sense of covariance, since the isolated right Gibbs state is invariant under its own motion. This rotates the weight to $(V\rho_\Lambda V^\dagger)^{\otimes2}$. Replace $V$ by $V_n$ in the conjugation and in the weight, using (5), norm contractivity of $\Pi$ and the pure-state representation of a weighted norm. Explicitly, for any bounded $B$ the norm in the rotated doubled weight equals $\|B(V\otimes V)\|_{\rho_\Lambda^{\otimes2}}$, so the cost of replacing the right factor is at most $2\|B\|\,\|V-V_n\|$.

As $W_n$ is supported in the window, $\Pi W_n$ is a contraction supported on the two copies of $L$. Take a convergent subsequence of these contractions at fixed $n,t$ as volume grows. The limit $M$ satisfies
$$
 \|W_n-M\|_{\eta_n^{\otimes2}}\le c\sqrt{D(r,t)}+c e^{-\mu(n-v_*t)}=:\delta_t. \tag{7}
$$
This statement depends only on thermal inputs. It furnishes a channel on $L$ with a guarantee valid even in the presence of an arbitrary external reference.

In detail, take an input on $XP_n$ with window marginal $\rho_{P_n}$, where $X$ is untouched. Apply $V_n$ on the window. Given only the resulting $L$, attach a second full window in state $\eta_n$. Apply the success operation $M$ to the two left portions, then undo $V_n$ on the auxiliary window and output its $A$. On failure prepare a fixed state on $A$, making the procedure trace preserving. If we could use $W_n$ instead, this would exactly return the original $XA$ marginal, because the two windows are first unevolved, then swapped on $A$ and reevolved, and the auxiliary evolution is undone. For any purification the successful vector before the undo step differs from the ideal one in norm by at most $\delta_t$. Its subnormalized density matrix differs in trace norm by at most $2\delta_t$, and the missing probability is at most $2\delta_t$. This proves trace-norm error at most $4\delta_t$.

The same channel works with asymptotic error at most $4\delta_t$ in the late-time limit if the actual starting window marginal converges to $\rho_{P_n}$. Indeed the square of the vector error uses the bounded observable $(W_n-M)^\dagger(W_n-M)$ on the two window marginals alone. The auxiliary copy is prepared independently. Correlations with arbitrarily many untouched sites do not affect this limit.

## 5. Entropy accounting and order of limits

Use $X$ for the rest of a long interval beyond the inside half-window. For a single cut write “in” for the time just before the window gate and “out” just after. Data processing through the channel of Section 4 and continuity of $S(A)$ and $S(A|X)$ imply, for fixed $t$ as $T\to\infty$,
$$
 I_{\rm out}(X:L)\ge I_{\rm in}(X:A)-e_t-o_T(1),
 \qquad e_t=o(t)
$$
along any sequence satisfying (2)'s hypothesis. For instance take $e_t$ equal to twice the continuity expression of Section 3 with $m+1$ replaced by $|A|$ and $\epsilon=\min(1,2\delta_t)$. This cost uses the small recovered dimension relative to the whole interval. It is uniform in $X$.

Since $S(X)$ is unchanged, subtracting mutual informations gives
$$
 S_{\rm out}(XL)-S_{\rm in}(XA)
 \le S_{\rm out}(L)-S_{\rm in}(A)+e_t+o_T(1)
 \le s r+o(t)+o_T(1).                                           \tag{8}
$$
In the last step local thermalization is used at fixed window size. The two local entropies approach $S((\eta_n)_L)$ and $S(\rho_A)$ respectively. Equation (6) and $S(\rho_{[1,m]})=sm+o(m)$ give the result. This is the price of **one** thermal strip per cut.

Apply (8) successively at the two ends, removing a width $r$ at each end on the earlier slice. In the first use the other gate may already have acted as part of the preparation of $X$. The two windows are disjoint, so it leaves the first window marginal unchanged. No two-window factorization is needed. In the second use take the interval already shortened at the opposite end. With the shell errors of Section 3 this yields
$$
 \limsup_{T\to\infty}\{g(T+t)-g(T)\}\le 2s\lceil vt\rceil+o(t).
$$
Indeed the large-interval upper limit is taken first at fixed $T,t$. The estimates are uniform in position, and reducing the length by a fixed integer leaves the upper limit unchanged. At each sufficiently large fixed step in the chosen sequence the increment bound with an arbitrarily small additional tolerance holds for every sufficiently late starting time. Iterate in steps of that length, using boundedness of $g$ on the first compact interval of starting times including remainders. Divide by the total time and finally let the step length diverge. This proves (2).

The argument uses the full thermal norm of a local operator basis and the integrated tail (1). No estimate identifying that tail from the order-one front alone, or a uniform finite-temperature extension to a higher-dimensional cut, is asserted.
