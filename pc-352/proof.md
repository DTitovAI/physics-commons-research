# An upper and lower bound on leakage from the 24-site PXP scar tower

Denis Titov, independent researcher, with OpenAI Codex assistance.

## Result

On a ring of 24 qubits with nearest-neighbor Rydberg blockade, a legal spin flip has matrix element one. The bare PXP Hamiltonian is $H=\sum_i P_{i-1}X_iP_{i+1}$. Partition the allowed states by Hamming distance $k$ from the alternating Néel state. A tower selects one unit vector $u_k$ in each of the 25 shells. The registered conditions impose invariance under translation by two and reflection about site zero, positive amplitudes, and squared overlap of at least 0.99 on each shell with the normalized forward-scattering vector $f_k$. Put $P=\sum_k |u_k\rangle\langle u_k|$ and $\ell=\|(I-P)HP\|_F^2/25$.

For the original forward-scattering tower $\ell=0.11157689155564796\ldots$. The submitted integer tower gives $\ell=0.05549094957511163\ldots$. The registered integer objective, $\lceil10^{12}\ell\rceil$, decreases from 111576891556 to 55490949576. The minimum squared overlap is 0.99000000499999… . The exact rational certificate below gives
$$0.05003513<\inf_P\ell(P)\le\ell_{\rm trial}<0.055490949576.$$
The trial reduces leakage by 50.2666% from the reference. Any further reduction within the admitted class is less than 9.832% of the trial's remaining leakage. The lower certificate permits signed and complex amplitudes within the symmetry sector. Section 4 gives a weaker bound valid at every even length $L\ge8$, independent of the overlap requirement.

## 1. Computing the attained value

Let $B_k$ take a configuration in shell $k$ to the sum of its allowed one-flip neighbors in shell $k+1$. Each edge of $H$ lies between adjacent shells. The normalized forward vector $f_k$ is obtained by applying $B_{k-1}\cdots B_0$ to the root and normalizing. In the symmetry sector all configurations in an orbit carry the same amplitude. Store one amplitude per orbit and use the orbit size as the weight in the inner product. The 103682 legal configurations have 4645 orbits.

Write $P_k=u_ku_k^\dagger$ and $h_k=\langle u_{k+1},B_ku_k\rangle$. The two directional squared residuals across interface $k$ sum to
$$\|B_ku_k\|^2+\|B_k^\dagger u_{k+1}\|^2-2|h_k|^2
=\|B_kP_k-P_{k+1}B_k\|_F^2.$$
Summing all 24 interfaces gives $25\ell$. In integer coordinates the norms and all squared hoppings, residuals and overlaps are rational. The independent orbit calculation and the official program agree, as fractions, on all 25 shell losses, all 24 squared hoppings, and the total normalized leakage. The numerical search used a gradient method on normalized vectors and projection onto the fidelity constraints. The certificates use the frozen integer vector and rational arithmetic.

## 2. A lower bound valid for every admissible tower

Denote the trial projections by $P^0_k$ and put $J_k(P)=B_kP_k-P_{k+1}B_k$. Let $F(P)=\sum_k\|J_k(P)\|_F^2$ and $F_0=F(P^0)$. For any $t\ge0$, completing the square gives
$$F(P)\ge t\sum_k \operatorname{tr}(G_kP_k)-t^2F_0.$$
Here the sum of traces equals $2\operatorname{Re}\sum_k\langle J_k(P^0),J_k(P)\rangle_F$. The coefficient matrices are
$$D_k=B_{k-1}B_{k-1}^\dagger+B_k^\dagger B_k,$$
$$G_k=D_kP_k^0+P_k^0D_k
-2B_{k-1}P_{k-1}^0B_{k-1}^\dagger
-2B_k^\dagger P_{k+1}^0 B_k.$$
Boundary terms with nonexistent neighbors are zero. For any nonnegative $\eta_k$ and any $\lambda_k$ satisfying
$$G_k-\eta_k f_k f_k^\dagger\succeq \lambda_k I,$$
the fidelity constraint gives $\operatorname{tr}(G_k P_k)\ge\lambda_k+0.99\eta_k$. This inequality holds for any trace-one positive matrix satisfying the same constraint. On the four one-dimensional shells the trace is known exactly. Sum the exact singleton values and the certified bounds for the other 21 shells to obtain a rational $b>0$. With $t=b/(2F_0)$,
$$\ell(P)\ge b^2/(100F_0)=0.05003514110035\ldots .$$

## 3. Checking the matrix inequality by exact arithmetic

The 21 integer pairs in the verification script fix both $\eta_k$ and $\lambda_k$. The following small-matrix check avoids numerical eigenvalue decisions.

Use unnormalized integer vectors $s_k$ for the trial tower and $a_k$ for the forward tower. Set $n_k=\|s_k\|^2$ and let $U$ have columns
$$s_k,\quad D_ks_k,\quad B_{k-1}s_{k-1},\quad B_k^\dagger s_{k+1},\quad a_k.$$
Then $G_k-\eta_kf_kf_k^\dagger=U C U^\dagger$. The nonzero entries of the real symmetric matrix $C$ are
$$C_{12}=C_{21}=1/n_k,\qquad C_{33}=-2/n_{k-1},\quad
C_{44}=-2/n_{k+1},\quad C_{55}=-\eta_k/\|a_k\|^2.$$
Ignore missing boundary terms. The Gram matrix $V=U^\dagger U$ has integer entries when the orbit multiplicities are included. The nonzero spectrum of $CV$ agrees with that of the Hermitian matrix $UCU^\dagger$, including multiplicities. Every additional eigenvalue is zero. On each interior shell $\lambda_k<0$. Compute the polynomial $\det(t I+CV-\lambda_k I)$ by Newton identities over the rationals. All coefficients are nonnegative and the leading coefficient is one. Consequently the polynomial is positive for every $t>0$. A negative eigenvalue of $CV-\lambda_k I$ would give a positive root. On the orthogonal complement of the five columns the shifted operator equals $-\lambda_k I$. This proves the matrix inequality on the entire symmetry sector. The calculations also verify the outward rounding in the result. [Exact certificate and verification code](verify.py)

## 4. Why no one-vector-per-shell symmetric tower closes exactly

Write $L=2m$, $m\ge4$. View the $m$ initially occupied sites as an $m$-cycle. Shell 1 has a single orbit and its unit vector $u_1$ is fixed up to phase. Acting with $B_1$ on the uniform choice gives $a f$, where $f$ is uniform on the $\binom m2$ pairs of deleted spins and $a^2=2(m-1)$. Set $A=B_2^\dagger B_2$. A pair connects to $m-2$ triple deletions, each with three predecessors. An adjacent pair also connects to a configuration with one insertion on the vacated bond, with a single predecessor. The row sum of $A$ is therefore $3(m-2)+1_{\rm adjacent}$. Its operator norm is at most $M=3(m-2)+1$, and
$$\min_\lambda\|(A-\lambda I)f\|^2=p(1-p),\qquad p=2/(m-1).$$

Let $u,v$ be any unit vectors on shells 2 and 3. Phases may be chosen so that $\langle u,f\rangle$ and $\beta=\langle v,B_2u\rangle$ are real and nonnegative. Define the residuals
$$e_1=a(f-\langle u,f\rangle u),\qquad e_2=B_2u-\beta v,\qquad e_3=B_2^\dagger v-\beta u.$$
Since $(A-\beta^2 I)u=B_2^\dagger e_2+\beta e_3$, $0\le A\le MI$ and $\beta^2\le M$, we have
$$\|(A-\beta^2 I)f\|\le (M/a)\|e_1\|+\sqrt M\,(\|e_2\|+\|e_3\|).$$
Cauchy–Schwarz bounds the sum of the three squared residuals below by $p(1-p)/(M^2/a^2+2M)$. A translation by one site exchanges the two alternating endpoints and reverses the shell distances. This gives the same obstruction at the opposite end on three disjoint directional residuals. Thus
$$\ell\ge\frac{2p(1-p)}{(2m+1)(M^2/a^2+2M)}>0.$$
At $L=24$ this elementary bound is $24/213125$. It applies even when the shell fidelity constraints are removed. It decreases to zero with length. The thermodynamic scar lifetime and the persistence of revivals remain open.

## Relation to earlier work

Turner et al. developed the forward-scattering basis for PXP scars. Bull, Desaules and Papić studied the variance of an approximate subspace and Hamiltonian perturbations. Pandey and Bar Lev obtained exact information on the conventional forward-scattering approximation. The earlier Commons submission #117 analyzed root-dependent failure at a fixed forward-scattering step. Here the Hamiltonian stays fixed while every admissible rung may vary. The main additions are the improved 24-site tower and its quantitative lower bound over the entire registered class. [Turner et al.](https://arxiv.org/abs/1806.10933) · [Bull, Desaules and Papić](https://arxiv.org/abs/2001.08232) · [Pandey and Bar Lev](https://arxiv.org/abs/2611.36263) · [Prior PC-324 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/117)
