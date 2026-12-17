# State-specific approximation

Use the original instantaneous ground vector throughout. The short Hamiltonian constructed here is never assumed gapped. All bounds polynomial in evolution time below mean a fixed $C(1+|t|)^M$ independent of $s,L,R$. We use (1) at weight at least eight in [proof.md](proof.md).

## A centered split

Fix $s$, set $K=H(s)$, $A=\dot H(s)$, and split
$$
 K=K_0+V,\qquad A=A_0+F.
$$
For each pair of distance $>R$ expand its Hermitian operator in products of a fixed bounded Hermitian onsite basis. Dimension is fixed, so each real coefficient is bounded by $C(1+d)^{-\alpha}$. In $V,F$ keep just the products centered **separately** at both endpoints, using the ground state of $K$. Move the remaining fields and scalar to $K_0,A_0$. Scalars can be distributed on single sites with the same incident bound. Thus $K_0,A_0$ have range $R$ with the original type of envelope. No derivative of any expectation is taken.

Write $V=\tfrac12\sum J_{ij}X_i\circ X_j$ with symmetric coefficients, labels including the basis type, and similarly for $F$. Define
$$
       b=R^{D-\alpha},\qquad h=R^{D/2-\alpha}.
$$
The absolute row sum is $O(b)$ and the Euclidean row norm is $O(h)$. The [quadratic lemma](variance.md) gives $\operatorname{sd}_\Omega F\le C\sqrt n\,h$, where $\operatorname{sd}_\Omega B=\|(1-P)B\Omega\|$. This seminorm is unchanged by $\tau^K_t$.

## Duhamel and one necessary field correction

Put $T(u)=\tau_u^{K_0}(A_0)$. The identity
$$
 \tau_t^K(A)=T(t)+\tau_t^K F+
    \int_0^t\tau_{t-u}^K i[V,T(u)]\,du                                      \tag{13}
$$
holds also at negative times by oriented integration. Put $D_i(u)=i[X_i,T(u)]$. The commutator integrand before propagation is
$$
 \sum_{ij}J_{ij} (D_i-\langle D_i\rangle)\circ X_j + C(u),\qquad
 C(u)=\sum_{ij}J_{ij}\langle D_i\rangle X_j.                                \tag{14}
$$
In general $C(u)$ cannot simply be dropped.

For the first sum apply (V) to a list consisting of all $X_j$ and the centered **pieces** of $D_i$. A piece comes from a term $T_Z$ containing the site of $i$ and stays on $Z$, with norm after centering at most $C\|T_Z\|$. At a fixed site its sixth incident moment summed over all $i$ is polynomial by the seventh moment bound on $T$. Total piece weight for each $i$ is polynomial too. Use a symmetric off-diagonal matrix between the two types of labels, repeating $J_{ij}$ for each piece on the $i$ side. Its maximum coefficient is $O(R^{-\alpha})$ and each squared row sum with the other list's weights is at most a polynomial times $h^2$, even in the direction summing over pieces. The first sum in (14) therefore has standard deviation at most a polynomial times $\sqrt n\,h$.

The one-site coefficients of $C(u)$ are at most a polynomial times $b$. Replace its evolution under $K$ by evolution under $K_0$. In a second application of (13) the difference is an integral of
$\tau^K_{t-u-v} i[V,\tau^{K_0}_v C(u)]$ for $v$ between $0$ and $t-u$. Before outer propagation this has incident norm with one size weight at most a polynomial times $b^2$. Indeed the incident sums of $V$ with any fixed size weight are $O(b)$, and those of the evolved field are polynomial times $b$ by Section 3 of the proof. Apply the overlap estimate (3) at coincident marks only, charging one additional size factor on each side. Equation (8) gives standard deviation at most a polynomial times $\sqrt n\, b^2$. Since $b^2\le h$ for $\alpha\ge3D/2$, we have proved
$$
 \operatorname{sd}_\Omega\left(\tau_t^K A-\widetilde T(t)\right)
      \le C(1+|t|)^M\sqrt n\,h,\quad
 \widetilde T(t)=T(t)+\int_0^t\tau^{K_0}_{t-u} C(u)\,du.                     \tag{15}
$$
Every evolution in the approximation uses the short Hamiltonian. The retained one-site field is state dependent. Bounding the full error by its operator norm here would give a different scale.

## Support, strength and transport

Filter $\widetilde T$ against $w$ from Section 4. To implement the filtered operator retain $|t|\le B\log^2(2L)$ and shells $q\le B'(1+B\log^2(2L))$ in the expansions of $T(t)$ and of the propagated onsite field. The field coefficients themselves can use the exact expectation in (14). By the support refinement and the filter decay, choosing $B,B'$ large depending on $N$ makes this additional error at most $O_N(L^{-N})$ in **operator norm**, since an incident bound times $n\le L^D$ bounds this norm. The resulting generator $G_R$ has range at most $C_N R\log^2(2L)$ and a uniformly bounded incident sum with one size weight, by the absolute polynomial estimates integrated against $|w|$. Truncation does not increase that sum. For a fixed onsite protecting group average its pieces over the group. Invariance of $P,G$ implies the same standard-deviation bound by convexity, and the supports are unchanged.

In the equation for the exact vector choose the phase with derivative compensating the scalar $\langle G-G_R\rangle$. Duhamel's formula using the approximate unitary on the left now integrates precisely the norm of $(1-P)(G-G_R)\Omega$ on the exact trajectory. By (15) this gives (2) before circuitization. The circuit approximation in [circuits.md](circuits.md) costs only an additional $O_N(L^{-N})$.
