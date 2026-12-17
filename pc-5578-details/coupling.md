# Coupling disjoint grand-canonical cells

Use the notation and active cubes of §§2–4 of [the main proof](proof.md), including $M\ge h^3$, $L=h^{-5/2}$, $t=\min(1,M^{1/3})$. We convert near minimizers on the finitely many disjoint cores of densities $v_i$ and integer total mean $n$ to a mixed $n$-body state of density $v=\sum v_i$ with
$$
 E\le\sum_i E_{\rm gc}(v_i)+CB .
$$

## 1. Variance budget at the correct length

Take normalized grand-canonical states with total error at most $B$. Decompose each by its number sectors. Let $\sigma_i$ be the density of a random normalized sector and $T_i$ its kinetic energy, with spin summed out in the density. The sectors can themselves be mixed. Let $S_i$ convolve with a smooth radial probability bump of radius $r_i=a_i^{-1/3}\le h^{-1}$. Then
$$
 U=\sum_i\mathbb E\left[T_i+D(S_i(\sigma_i-v_i))\right]\le C t B/h. \tag{8}
$$
Put $D(\nu,\zeta)=\frac12\iint |x-y|^{-1}d\nu(x)d\zeta(y)$, so the full interaction of two cells is $2D(\nu,\zeta)$. Below $D(\nu)=D(\nu,\nu)$. For $k$ points let $\mu=\sum_j\delta_{x_j}$. In $D(S_i\mu)$ each distinct pair contributes at most its original cost by Newton applied to the radial difference kernel. Self terms contribute exactly $kD(S_i\delta_0)=C k/r_i$. Within a normalized sector, take the configuration expectation (including spin), then use convexity and $\mathbb E_{\rm conf}\mu=\sigma_i$ to obtain
$$
 P_i\ge D(S_i\sigma_i)-C k/r_i.
$$
In particular the squared smeared norms are integrable by finite energy and finite mean count. Since $\mathbb E\sigma_i=v_i$, expansion gives
$$
 \mathbb E D(S_i\sigma_i)
 =D(S_i v_i)+2D(S_i v_i,S_i\mathbb E(\sigma_i-v_i))
      +\mathbb E D(S_i(\sigma_i-v_i))
 =D(S_i v_i)+\mathbb E D(S_i(\sigma_i-v_i)).
$$
The difference between the Coulomb kernel and the twice-smeared kernel lies between zero and $1/|x|$ and vanishes for $|x|>2r_i$. Its $L^1$ norm is at most $C r_i^2$. Therefore
$$
 \mathbb E(T_i+D(S_i(\sigma_i-v_i)))\le
 \mathbb E(T_i+P_i)-D(v_i)+C\left(r_i^2\|v_i\|_2^2+r_i^{-1}\int v_i\right).
$$
Both errors are at most $C a_i^{4/3}L^3$. By (4), summation gives at most $C(B+\sum_i w(a_i)L^3)$. Comparability makes the sum at most $C\int w(\rho)$ on the active region. For $M\le1$ use $w(r)\le2M^{1/3}r$ there, otherwise $w\le2W$. Thus the right side is at most $C(B+t B/h)\le C'tB/h$ as $h\le t$. This proves (8).

## 2. Two distant opposite increments

For two signed cell-density changes $u_i,u_j$ of opposite total integrals (equal in magnitude), let $d$ be the distance between cube centers, $d\ge 20L$. Then
$$
 \iint\frac{u_i(x)u_j(y)}{|x-y|}\,dx\,dy
 \le C(L/d)^3\left[D(S_i u_i)+D(S_j u_j)\right]. \tag{9}
$$
The left side is unchanged by both radial smearings since the enlarged supports are disjoint. Write $A_i=D(S_i u_i)^{1/2}$ and similarly for $j$. If a signed density $\nu$ on a ball of radius $2L$ has norm $A=D(\nu)^{1/2}$, testing against a smooth function $g$ minus its value at the center $o$ costs at most $CA L^{3/2}\sup_{B(o,3L)}|\nabla g|$. Multiply by a cutoff at $3L$ and use Coulomb duality. Likewise $|\int\nu|\le C A L^{1/2}$. Write each smeared charge as its mass at the center plus the functional that tests differences. With masses $q_0,-q_0$ the interaction is bounded above by
$$
 -q_0^2/d+C|q_0|L^{3/2}(A_i+A_j)/d^2+C L^3 A_iA_j/d^3.
$$
For the last term use the difference estimate in both variables on the mixed derivative scale $C/d^3$. Completing a square gives (9).

## 3. Rounding and the last cluster

First express each cell law of particle number as a mixture of laws on at most two counts each with the same mean. For example couple the equal total deficits below and excesses above the mean, measured as probability times absolute distance from the mean. A matched amount $z$ at distances $a,b>0$ uses masses $z/a,z/b$ at the two counts. Keep an atom at the mean unchanged. This works also for countable laws of finite mean. Choose the resulting pairs independently and keep the fixed sector states. Mean densities remain unchanged after averaging. The expected cross energy initially equals the cross direct energy, by independence.

While two cells with unresolved counts have center distance $d\ge 20L h^{-1/3}$, choose such a pair deterministically from the current data. Move their two mixing parameters along the line preserving the sum of the mean counts, to one of the two endpoints in the unit square with probabilities retaining the conditional means. At least one count becomes certain. The total mean stays exactly $n$. Here are details of the estimate, including the possibility of repeated moves of a cell.

## 4. Orthogonality and energy accounting

Let $\mathcal F_0$ be trivial. Step one discloses the independent two-count laws. Later steps disclose the random endpoint at the chosen pair. Add constant steps after termination up to the number of cells plus one. Write $b_i^r$ for the current mean density, initially $v_i$. It is the average of the fixed sector densities with the current weights. The conditional mean of every weight at the next step equals its current value. This applies also to weighted kinetic and pair energies. These random variables are measurable since all count choices range over countable sets and the tie rule is deterministic.

In the direct sum of Coulomb Hilbert spaces put $Y^r=(S_i(b_i^r-v_i))_i$ and $\Delta^r=Y^r-Y^{r-1}$. Jensen in each cell, followed by averaging the weights, gives at any stage $r$
$$
 \mathbb E\|Y^r\|^2\le\sum_i \mathbb E D(S_i(\sigma_i-v_i))\le U.
$$
For $s<r$ the earlier increment is $\mathcal F_{r-1}$-measurable, so
$\mathbb E\langle\Delta^s,\Delta^r\rangle=
\mathbb E\langle\Delta^s,\mathbb E[\Delta^r\mid\mathcal F_{r-1}]\rangle=0$.
This is valid even coordinate by coordinate for a cell selected both times. Consequently $\sum_r\mathbb E\|\Delta^r\|^2=\mathbb E\|Y^{\rm end}\|^2\le U$.

Use the product of the current ensembles at each stage. Its cross cost is $\sum_{i<j}2D(b_i^r,b_j^r)$ since supports are disjoint. The first disclosure preserves this in expectation by independence. At a later move the linear terms against the previous densities have conditional mean zero. The only quadratic term is the mutual interaction of the changed cells $i,j$. Their unsmeared increments have opposite equal masses. Apply (9) before averaging. Since $(L/d)^3\le h/20^3$, this signed term is bounded above by $Ch\|\Delta^r\|^2$. Sum expectations over steps to obtain at most $ChU\le CtB$. Internal energies are unchanged in expectation. At the end we will subtract the direct term for the full averaged density, so the initial cross cost cancels exactly with its cross part.

## 5. The last cluster and its bias

At termination the unresolved set $J$ has diameter at most $20L h^{-1/3}$ in centers, hence size at most $C h^{-1}$. Its total conditional mass is an integer, as all other counts are fixed. With $b_i$ denoting the terminal conditional density in this paragraph only, let $m_J=\sum_{i\in J}\int b_i$ and $T_J$ the sum of their conditional kinetic energies. Then
$$
 \mathbb E m_J \le C\left(h^{-1} L^3 M + (h^{-1} L U)^{1/2}\right)
 \le C h B/t . \tag{10}
$$
To see the size bound, balls of radius $L/3$ around the centers are disjoint and lie in a ball of radius $21L h^{-1/3}$ around any one of them. For the mass, the deterministic contribution $\sum_{i\in J}\int v_i$ is at most $C h^{-1} L^3 M$. Each enlarged support fits in a ball of radius $2L$, and smearing preserves the integral. By the cutoff test in §2 and Cauchy–Schwarz, on every outcome,
$$
 \left|\sum_{i\in J}\int(b_i-v_i)\right|
 \le C L^{1/2}|J|^{1/2}
 \left(\sum_{\text{all } i}D(S_i(b_i-v_i))\right)^{1/2}.
$$
Taking expectation with Jensen proves the first inequality of (10). Dividing the first term by $h B/t$ gives at most $Ch^{3/2} t M^{-3/4}$ by (1). The square of the corresponding ratio for the second term is at most $Ct^3 L/(h^4 B)\le Ch^{9/2} t^3 M^{-7/4}$. For $h^3\le M\le1$ these are bounded by $Ch^{1/4}$ and $Ch^{9/4}$ respectively. For $M\ge1$ use $t=1$. This proves (10) without treating the random set as independent.

## 6. Exact count and cost of replacement

On a fixed terminal outcome let $\gamma$ be the one-body matrix of the product in $J$, with density $b_J=\sum_{i\in J}b_i$ and kinetic energy $T_J$. Its trace is the integer $m_J$ and $0\le\gamma\le1$ by the Pauli bound. Use vacuum for zero trace. In its natural orbital basis round the occupations to zeros and ones using the same two-coordinate endpoint move, now keeping their sum fixed in $[0,1]^2$. A pair product has nonpositive expected increment because the changes are opposite and centered, and any other product has zero expected change. Thus for distinct orbitals $u,v$ the joint probability is at most $p_u p_v$ for original occupations $p_u,p_v$.

For infinite rank truncate after $s$ terms and place the remaining mass, eventually below one, in the next entry. These vectors have exact trace and converge in $\ell^1$. The fixed-size subset laws are tight since the chance of selecting any index beyond $l$ is bounded by the expected count there, uniformly small for large $l$. A limiting subsequence preserves the marginals and pair inequalities. The resulting mixture of Slater determinants has one-matrix $\gamma$ and therefore the same kinetic energy by monotone approximation of the positive kinetic form. Its pair cost is bounded by
$$
 \sum_{u<v}p_u p_v V_{uv}\le D(b_J)
$$
since the determinant pair costs $V_{uv}$ are nonnegative and the exchange term is subtracted. This is also the construction of the one-matrix bound in [LLS §3.3](https://arxiv.org/abs/1903.04046v2). The choices needed here are countable across outcomes.

Let $P_J$ denote the old product pair cost, including interactions within $J$. The grand-canonical Lieb–Oxford inequality gives $P_J-D(b_J)\ge-C\int b_J^{4/3}$. This is the version with the averaged density, as recalled in LLS. The usual electrostatic proof tests each configuration against the same reference density $b_J$ and averages the linear term. A sector-by-sector bound on separate $L^{4/3}$ integrals would not suffice. The fermionic kinetic Lieb–Thirring bound for $0\le\gamma\le1$ gives $\int b_J^{5/3}\le C_q T_J$. Hence the extra cost is at most
$$
 C\int b_J^{1/2} b_J^{5/6}
 \le C_q(m_J T_J)^{1/2}.
$$
Cross terms with the fixed outside cells are unchanged by preservation of the density in $J$. Pointwise $T_J$ is at most the sum of all terminal kinetic energies. Its expectation is thus at most $U$. Cauchy–Schwarz on the outcome space now gives
$$
 C_q\mathbb E\sqrt{m_J T_J}\le C_q\sqrt{\mathbb E m_J\,\mathbb E T_J}
 \le C_q\sqrt{(hB/t)(tB/h)}= C_q B.
$$
Every final product has count exactly $n$. Antisymmetrization on the disjoint one-particle spaces preserves its density and additive kinetic energy. Mixing over outcomes returns $v$ and the claimed bound.
