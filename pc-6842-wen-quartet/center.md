# Centering the bath and the coercive form

Continue [the theorem](theorem.md), [field estimates](field.md) and [spin lemma](spin.md). Work in either well $\sigma$. Reflect the oscillator coordinates by $\sigma$, so in the reflected coordinates $u=R^T x$ is near the positive $m$. In this file $S_i=\sigma W_i$, and the Hamiltonian becomes
$$
 B(x)-\sigma J\sum_i S_i-\sum_i u_i F_i,\qquad
 F_i=A S_i+\sigma v_i X_i.
$$

## 1. A single fixed center in each well

For a candidate vector $b\in[A/2,3A/2]^N$ set $m_b=2G b$ and freeze the spin Hamiltonian there, divided by $L$:
$$
 K_b=-\sum_i \frac{A(m_b)_i+\sigma J}{L} S_i
      -\sum_i\frac{\sigma v_i(m_b)_i}{L}X_i.
$$
By (3), $c_0 L\le (m_b)_i\le C_0 L$, so the coefficients $k_i=(A(m_b)_i+\sigma J)/L$ lie in a fixed positive interval for large $L$, even in the opposite well. The perturbation strength of this spin problem is at most $C\epsilon$. Apply (10). Denote its rank-four bottom projection by $\Pi_b$ and the transporting unitary by $U_b$. In particular $U_b^\dagger F_i U_b-A S_i$ is rapid of strength $C\epsilon$.

The map $b\mapsto(\operatorname{tr}(\Pi_b F_i)/4)_i$ is continuous by the spin gap and differs componentwise from $A$ by at most $C\epsilon$. Brouwer's theorem gives a fixed point for small $\epsilon$. Choose one, and from now on fix $b$, $U=U_b$, $K=K_b$, and $m_b$. We have $\|m_b-m\|_2\le C\epsilon L^2$. No uniqueness or regularity of the choice as a function of couplings is needed.

Translate $x=x_0+z$ with $x_0=2h^{-1}Rb$ and put $y=R^T z$. This translation and the spin change of basis $U$ are fixed unitaries. Write $\widetilde H$ for $H$ in these coordinates. With $\mu=\operatorname{tr}(P U^\dagger K U)/4$ and $C_*=b^TG b+L\mu$, expansion gives
$$
 \widetilde H-C_*
 = B(z)+2L\sum_i k_i n_i + L\left(\sum_{i,r}D_{ir}+D_{\rm rem}\right)
     +2A\sum_i y_i n_i-\sum_i y_i T_i,                               \tag{12}
$$
where $T_i=U^\dagger F_i U-A S_i-(b_i-A)I$. In fact the oscillator cross term is $b\cdot y$, which cancels the mean band force. The $T_i$ have rapid strength $C\epsilon$ and $\operatorname{tr}(P T_i)=0$. Averaging the energy over the four code states with centered oscillator vacuum proves $E\le C_*$ in either well. This uses the trace average, even if the four frozen spin levels differ.

## 2. The small linear term

Take a rapid decomposition of each $T_i$ and center each summand separately by its normalized code trace. The scalar subtractions sum to zero. For radii up to a small constant times $L$, (9) gives
$$
  T_i=\sum_r T_{ir}+T_{i,\rm rem},\qquad
  (I-Q_{ir})T_{ir}(I-Q_{ir})=0,\qquad
  \|T_{ir}\|\le C_p\epsilon(1+r)^{-p} ,
$$
with enlarged boxes as necessary and remainder $O(\epsilon L^{-\infty})$ in norm. This property permits creation of defects from the vacuum. In contrast, the $D_{ir}$ in (10) annihilate it.

For a vector $f$ decompose the expectation of $y_i T_{ir}$ by inserting $Q_{ir}$ on one side or the other, to bound its absolute value by $2\|T_{ir}\|\|Q_{ir} f\|\|y_i f\|$. Apply the scalar inequality with weights $L$ and $1/L$, sum over centers and then radii as in (11), and use (7). We obtain
$$
 \sum_{i,r}|\langle f,y_i T_{ir} f\rangle|
 \le C\epsilon\,\mathcal M[f],\qquad
 \mathcal M[f]=B[f]+L\langle f,(M+I)f\rangle .                         \tag{13}
$$
The summed remainders in (12) cost $O(\epsilon L^{-\infty})\mathcal M[f]$ by (7), including the $L$ factor in front of $D_{\rm rem}$. The same estimates apply to radius tails $r\ge L^\beta$ at every fixed $\beta>0$ with this superpolynomial factor. Equations (11) and (13) hold without any localization of the oscillator.

## 3. The large diagonal term

Now restrict $f$ to the well $\|u-m\|_2\le\delta L^2$ in reflected coordinates, so that $\|y\|_2\le2\delta L^2$ for $\epsilon$ small in terms of $\delta$. Where $y_i\ge-\alpha L$ with $\alpha=k_0/(2A)$ we retain at least $k_0 L n_i$ from the two diagonal defect terms in (12). Everywhere,
$$
  2(L k_i+A y_i)n_i
   \ \ge\ k_0 L n_i - \frac{2A}{\alpha L} y_i^2\mathbf1_{|y_i|\ge\alpha L} I.
$$
Use (8) to absorb the last term. Consequently, uniformly in the well,
$$
 \langle f,(\widetilde H-E)f\rangle
 \ge (1-C\delta-C\epsilon)B[f]
  +(k_0-C\epsilon)L\langle f,M f\rangle
  -C(\delta^2+\epsilon)L\|f\|^2 .                                   \tag{14}
$$
The constants here can be fixed using only $A,t,J$ and a common starting upper bound on $\epsilon$. In particular $k_0$ was chosen on the entire cube before choosing $\delta$.

First choose $\delta$ sufficiently small, then $\epsilon_0>0$ sufficiently small for (6), the fixed point, the well containment, the spin lemma and (14). The choices need no knowledge of the requested power in (2). For large $L$ and vectors in the well we conclude
$$
 \begin{aligned}
 \mathcal M[f]&\le C\big(\langle f,(\widetilde H-E)f\rangle+L\|f\|^2\big),\\
 \mathcal M[f]&\le C\langle f,(\widetilde H-E)f\rangle\quad\text{if }P f=0.
 \end{aligned}                                                       \tag{15}
$$
The second line uses $M\ge I-P$. It is essential here that the error on the last line of (14) can be made a small multiple of $L$, rather than an uncontrolled cost of order $L^2$.

The [last step](quartet.md) localizes in the distance to the code. A bound only on $M$ would be insufficient because a long string can have few endpoints.
