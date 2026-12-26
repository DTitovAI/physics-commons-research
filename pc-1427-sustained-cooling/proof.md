# The best sustained cooling of two qubits under bounded parity-preserving control

## 1. Model, objective and answer

[PC-1427](https://openrsi.foundation/openrsi-physics/commons/p/PC-001427/) asks for a specified continuous-coupling model, its optimal sustained pure-state population, and a comparison of autonomous and time-dependent couplings. It is motivated by [Jacobs, Problem 6](https://arxiv.org/pdf/1304.0819). The minimum over the attracting cycle matters here. A good state at one selected time can give a different answer.

Consider two qubits, in order plant and helper, in a fixed frame with $\hbar=1$. Start in $\operatorname{diag}(1-p,p)\otimes |0\rangle\langle 0|$, $0<p\le 1/2$. Write $n=|1\rangle\langle1|$, $Z=I-2n$, $\sigma_-=|0\rangle\langle1|$, $\sigma_+=\sigma_-^\dagger$. Our fixed master equation is
$$
 \dot\rho=-i[H_0+H_c(t),\rho]+\gamma(1-p)\mathcal D[\sigma_-^S]\rho+
 \gamma p\mathcal D[\sigma_+^S]\rho+\kappa\mathcal D[\sigma_-^A]\rho+
 \sum_{j=S,A}\tfrac{\nu_j}2\mathcal D[Z_j]\rho,
 \qquad \mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2.
$$
Here $\gamma,\kappa>0$, $\nu_j\ge0$. The helper has a cold loss port. These local generators define the model even during strong drive. We make no bath derivation for an interacting system.

$H_0$ is fixed diagonal. The available controls are the two complex off-diagonal entries within the parity blocks and their Hermitian conjugates, with **no** diagonal retuning. In the ordered blocks $(10,01)$ and $(00,11)$ they are respectively
$$
 \begin{pmatrix}0&-i\bar u\\iu&0\end{pmatrix},\quad
 \begin{pmatrix}0&-i\bar v\\iv&0\end{pmatrix}.
$$
Thus $\|H_c\|_{\mathrm{op}}=\max(|u|,|v|)\le g$ with $g>0$. Both may be on at full strength. Allow bounded measurable controls, including arbitrary phase modulation. Constant and periodic refer to this **same fixed frame** and hardware. There are no local pulses, measurements or resets. Denote the second minus first diagonal energy in the two blocks by $\Delta,\Sigma$. An energy mismatch cannot be silently removed from the autonomous problem by changing the control set.

For plant and helper excitation probabilities $x,y$, maximize
$$
 P_{\rm sus}=\liminf_{t\to\infty}(1-x(t)).
$$
Periodic controls have a globally attracting cycle, so this equals its minimum ground probability (§3). Define
$$
 m=(\gamma+\kappa)/2,\quad l=m+\nu_S+\nu_A,\quad
 R_\Delta=\frac{2g^2 l}{l^2+\Delta^2},\quad R=\frac{2g^2}{l},\qquad
 F(r)=\frac{p}{1/\gamma+1/\kappa+1/r},\qquad
 P(r)=1-p+F(r)/\gamma,
$$
with $F(0)=0$.

**Theorem.** The best constant interaction gives $P(R_\Delta)$. The best sustained value over all time-dependent interactions is $P(R)$, attained by a periodic control. Specifically take $v=0$, and use $u=g$ in the constant problem and $u(t)=g\exp(-i\Delta t)$ in the driven problem. Both prescriptions allow a fixed extra phase. The gain is strictly positive exactly for $\Delta\ne0$. Even allowing both parity blocks and nonperiodic switching cannot raise the floor. All conclusions hold from every initial two-qubit density matrix.

The upper bound on the floor uses neither a slow-control approximation nor a weak-noise expansion. It does not optimize transient peaks or allow interactions breaking parity.

## 2. Current and coherence identities

Use $z=x-y$, $e=1-x-y$ and let $c=\rho_{01,10}$ and $f=\rho_{11,00}$ be the lower left entries of the respective blocks. Their population differences are $z,e$. For the two currents $J=2\operatorname{Re}(\bar u c)$ and $K=2\operatorname{Re}(\bar v f)$,
$$
 \dot x=\gamma(p-x)-J+K,\quad \dot y=-\kappa y+J+K,\quad
 \dot c=-(l+i\Delta)c+uz,\quad \dot f=-(l+i\Sigma)f+ve . \tag{1}
$$
Indeed each controlled block moves probability from its first to its second basis state at the indicated signed rate. Both coherences differ on both sites, so the jump gain of a local raising or lowering operator contributes zero, and the two anticommutator rates add to $m$. Cross-parity entries cannot enter (1). It follows that
$$
 (|c|^2)'=-2l|c|^2+Jz,\qquad (|f|^2)'=-2l|f|^2+Ke. \tag{2}
$$
Write $\langle\cdot\rangle$ for a mean from 0 to $T$ and $o(1)$ for terms going to zero as $T\to\infty$. Averages need not converge. Bounded total derivatives contribute $O(1/T)$ when their primitives are bounded. By $J^2\le4g^2|c|^2$, and similarly for $K$, for every fixed $w\ge0$
$$
 0\le\left\langle Jz-J^2/R+w(Ke-K^2/R)\right\rangle+o(1). \tag{3}
$$
A signed current can fluctuate or reverse. In particular $K$ is not assumed nonnegative under driving.

## 3. Attraction and the autonomous optimum

Here is a contraction argument for the **full** density matrix. On any positive time interval the no-jump propagator is an invertible matrix $V(t,s)$, the fundamental solution with generator $-iH-\tfrac12\sum L_j^\dagger L_j$ including rates in the jumps. Iterating variation of constants in the jump gains expresses the channel as a convergent sum of positive maps, with ordered times integrated over simplexes. Convergence follows from the exponential-series bound for bounded coefficients. Each ordered path uses a product of $V$'s and jump matrices.

For any nonzero pure input the support of its output contains $|00\rangle$. To check this, let all jumps in a prescribed finite word approach the terminal time in order. Every vector orthogonal to the output support has zero squared overlap with the path vector almost everywhere, hence everywhere up to this endpoint by continuity of the propagators. Thus the support contains the result of applying the word directly to the nonzero no-jump vector at the endpoint. If that vector has an excited-helper component, lower the helper. Otherwise leave it alone. The vector now has helper ground and a nonzero plant vector. Lower an excited component if present, or keep the ground vector. The same support property holds for mixed inputs by positivity.

Consequently no two output states have trace distance one, as that would require orthogonal supports. Compactness gives a maximum strictly below one on the state-pair space. By applying it to the normalized positive and negative parts of a traceless Hermitian difference, this bounds the contraction coefficient of the channel strictly below one. The period map therefore has a unique attracting fixed point, and trace-distance contractivity within a period gives attraction to the cycle. For constant controls the fixed point of any one positive time map is stationary by commutation with all other time maps and uniqueness.

At constant $u,v$, set $r=2|u|^2l/(l^2+\Delta^2)$, $s=2|v|^2l/(l^2+\Sigma^2)$. At stationarity (1) gives $J=rz$, $K=se$. With $v=0$ the answer is
$$
 x_r=p-F(r)/\gamma,\qquad y_r=F(r)/\kappa .
$$
In particular $x_r\le p$ and $y_r<p$, hence $1-x_r-y_r>0$. Reinstating $K$ shifts $x_r,y_r$ by
$$
 \frac{K}{\gamma\kappa+r(\gamma+\kappa)}(\kappa+2r,\gamma+2r).
$$
The scalar equation $K=s(1-x-y)$ now gives $K\ge0$, strictly if $s>0$. Thus pair creation never helps the autonomous problem. Monotonicity in $r$ gives the stated constant optimum. In the driven construction, $\exp(i\Delta t)c$ obeys the resonant constant equation and $v=0$. The occupation limit is exactly the one for $r=R$, giving the claimed periodic floor.

## 4. The bound for arbitrary drive

Write $F=F(R)$ in this section and put
$$
 x_*=p-F/\gamma,\quad y_*=F/\kappa,\quad z_*=F/R,\quad
 s_*=x_*+y_*,\quad e_*=1-s_*>0.
$$
Suppose a law beats the asserted floor. Then $a=x_*-x\ge\epsilon>0$ eventually. Put $d=y-y_*$ and $j=J-F$. By (1)
$$
 j-K=\gamma a+\dot a,\qquad j+K=\kappa d+\dot d .
$$
Since $z=z_*-a-d$, $e=e_*+a-d$, expansion of (3) gives
$$
 0\le -\gamma p\langle a\rangle+(w e_*-s_*)\langle K\rangle
 -\langle Q_w\rangle-\langle j^2+wK^2\rangle/R+o(1), \tag{4}
$$
where
$$
 Q_w=\tfrac12\left[(1+w)(\gamma a^2+\kappa d^2)
                +(1-w)(\gamma+\kappa)ad\right].
$$
For detail, the linear terms before averaging are $-F(a+d)-z_*j+w e_* K$. Use $\langle j\rangle=\gamma\langle a\rangle+\langle K\rangle+o(1)$ and $\kappa\langle d\rangle=\gamma\langle a\rangle+2\langle K\rangle+o(1)$. Before averaging the extra linear derivative is $-x_*\dot a+y_*\dot d$. The mixed products $j(a+d)+wK(d-a)$ equal $Q_w$ plus the derivative of $((a+d)^2+w(d-a)^2)/4$. This identity retains the fluctuations even for unbounded switching frequency.

**Case $s_*\le1/2$.** Choose $w=s_*/e_*\le1$. The linear $K$ term vanishes. Positivity of the actual auxiliary occupation gives $d\ge-y_*$ and
$$
 Q_w\ge-\tfrac12(\gamma+\kappa)y_* a\ \ge-\tfrac12\gamma p a
$$
on the eventual tail, since $y_*\le\gamma p/(\gamma+\kappa)$. The initial bounded segment has vanishing weight. This contradicts (4). The quadratic form need not be positive semidefinite on the whole plane.

**Case $s_*>1/2$.** Necessarily $\gamma>\kappa$ since $s_*=p+F(1/\kappa-1/\gamma)$. We show that the putative floor implies
$$
                   \liminf_{t\to\infty}(d-a)\ge0 . \tag{5}
$$
Take the two unnormalized block radii
$$
 E=(e^2+4|f|^2)^{1/2},\quad Z_o=(z^2+4|c|^2)^{1/2},\quad
 b=(\gamma-\kappa)/2,\quad \alpha=m-\gamma p,\quad \beta=\gamma p-b .
$$
Here $0<b<m$ and $|\beta|\le\alpha$ since $\alpha+\beta=\kappa$, $\alpha-\beta=\gamma(1-2p)$. Equations (1)–(2) cancel the drive terms:
$$
 EE'\le -mE^2+(\alpha+bz)e,\qquad
 Z_o Z_o'\le -m Z_o^2+(\beta+be)z. \tag{6}
$$
The omitted terms are $-4(l-m)$ times the respective squared coherences. Use $U=\limsup E$, $V=\limsup Z_o$. From $Z_o'\le-mZ_o+|\beta|+b E$ follows $mV\le|\beta|+bU$. Norms of the vectors are absolutely continuous, with zero derivative almost everywhere on their zero sets.

Suppose $U>e_*$. When $e<0$, the first inequality in (6) gives
$$
 E'\le -mE+\max(0,b Z_o-\alpha).
$$
The maximum accounts for $|e|/E$ possibly being small. The limiting upper bound for the forcing is at most $b^2 U/m<mU$, using the bound on $V$ and $|\beta|\le\alpha$. When $e\ge0$, substitute $z=e+2x-1$ to obtain
$$
 \alpha+bz=\kappa e_*-(\gamma-\kappa)a+be,\qquad
 EE'\le-\kappa E^2+\kappa e_* E
$$
eventually, since $m-b=\kappa$ and $a\ge0$. In both cases on a sufficiently late tail, $E'$ is strictly negative by a fixed margin whenever $E$ is above some fixed level strictly between $e_*$ and $U$. Integrating on the components above that level precludes this limsup. Therefore $U\le e_*$. Since $e=e_*+a-d$, (5) follows. In particular this proof does not presume positive even-block polarization at every time.

Now set $w=1$. Then $Q_1=\gamma a^2+\kappa d^2\ge0$, and (5) implies $\langle K\rangle\ge-\gamma\langle a\rangle/2-o(1)$ by the two current balances. Since $1-2s_*<0$, (4) implies
$$
          0\le-\gamma(p+1/2-s_*)\langle a\rangle+o(1).
$$
But $s_*\le p+y_*<p+1/2$, again a contradiction. This proves the theorem.

## 5. Consequences and checks

For a tolerance $\eta>0$, either optimal regime gives ground probability at least $1-\eta$ precisely if
$$
             p\frac{\gamma(1/\kappa+1/r)}
                        {1+\gamma(1/\kappa+1/r)}\le\eta
$$
with $r=R_\Delta$ or $R$. The autonomous formula in §3 tests an individual pair of couplings as well. With $g,\kappa,p,\Delta,\nu_j$ fixed and $\gamma$ small, put $l_0=\kappa/2+\nu_S+\nu_A$. The optimal infidelity is
$$
 p\gamma\left(\frac1\kappa+\frac{l_0^2+\Delta_{\rm eff}^2}{2g^2l_0}\right)
 + O(\gamma^2),
$$
where $\Delta_{\rm eff}=\Delta$ for constant control and zero for phase tracking. If the helper loss itself is a design choice, the driven optimum at fixed $\gamma,p,g,\nu_j$ occurs exactly at $\kappa=2g$: minimize $1/\kappa+(\gamma+\kappa+2\nu_S+2\nu_A)/(4g^2)$ by differentiation. Both vanishing and diverging loss lead back to the thermal plant value. This is a sweep with controls held fixed in strength. The two endpoint limits do not assert uniqueness at zero loss.

For exchange alone one can even bound the long-time **mean** performance. Set $v=0$ and use a subsequence on which the mean current tends to $I$. In $\langle J(x-y)\rangle$ the covariance terms are $-\gamma\operatorname{Var}x-\kappa\operatorname{Var}y+o(1)$ by (1). Thus $I^2/R\le I[p-(1/\gamma+1/\kappa)I]$, proving $I\le F$. This shorter proof would not justify throwing away the signed pair current under general drive.

## 6. Relation to prior work

The stationary exchange calculation has a precedent in [Khandelwal, Palazzo, Brunner and Haack, Eqs. (6)–(8)](https://arxiv.org/pdf/2003.01426) for a detuned two-qubit local master equation. With zero extra dephasing and a cold second bath the exchange occupations agree. [Harwood, Brunelli and Serafini](https://arxiv.org/pdf/2204.00479) compare discrete collisions with fresh controllers. [Jacobs et al.](https://arxiv.org/pdf/1407.4883) derive cooling results for an oscillator. [PC-2574, #6767](https://github.com/OpenRSI-Foundation/physics-commons/issues/6767) concerns the slow-control leading coefficient with much more flexible auxiliary resources. [PC-1431, #8968](https://github.com/OpenRSI-Foundation/physics-commons/issues/8968) uses the same two parity sectors for a terminal objective. Its adjoint length comparison and terminal stopping rule do not prove a floor bound. Here we instead average two coupled coherence balances and constrain both forward radii on the eventual tail. The optimization includes pair driving at every time and every ratio of the two positive bath rates.

The claim is for the fixed resources of §1. With a continuously tunable diagonal detuning the autonomous comparison could change. If arbitrary time-dependent rotating frames count as autonomous at no cost, the phase advantage would lose its stated meaning. No universal optimality under arbitrary two-qubit Hamiltonians or different dissipators is claimed.
