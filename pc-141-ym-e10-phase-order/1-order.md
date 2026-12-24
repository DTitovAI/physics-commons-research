# 1. Finding the order of a local mean from the unselected table

Use the hypotheses in [the main statement](proof.md). This argument includes the case of a selected point of zero probability. Let $h>0$, let $O$ have time coordinates in $(h,2h)$ and bounded spatial coordinates, and let $\mathcal A$ be the rational complex span of the local positive words, including the empty word. Sites in an arbitrary countable dense grid suffice. Rationality is used for countability. Fix the time step before taking a limit. Denote the mixed measure by $\nu$.

For any positive-time polynomial $B$ in separated words put

$$
 K_x(B,t)=S_x((\theta B)\tau_t B),\qquad
 K(B)=S((\theta B)B),\qquad D=1-\tau_h .
$$

These are quadratic expressions, with all cross terms retained. Time reflection on the left includes the adjoint and conjugation of scalars. Each strict word in a sum may be translated into positive time when representing its mean. One must then use that particular translated sum consistently in a Gram norm.

## A stationary regression

For a fixed such $Y$, define

$$
 P(Y)=\inf_{C\in\mathcal A} K(Y+DC).
$$

Then
$$
 P(Y)=\int_X |m_x(Y)|^2\,d\nu(x). \tag{1}
$$

Indeed $\tau_h$ induces the positive self-adjoint contraction $U$ on the mixed Gram completion. This follows also by integrating the phase Gram kernels with the shift on either side. Nulls are respected by contractivity, and the shifts preserve the positive-word domain. The closure of $(I-U)V(\mathcal A)$ is $(\ker(I-U))^\perp$ by local totality and self-adjointness. Thus the infimum is the squared norm of projection onto the entire invariant subspace. To evaluate it, $U^n$ tends strongly to this projection. In each phase the corresponding projection is onto the vacuum. The phase integrand for the norm squared at step $n$ is bounded by $K_x(Y,0)$, continuous on a compact space. Dominated convergence proves (1). In particular subtracting $|S(Y)|^2$ instead can leave the variance of the phase means.

## Order by polarization

Write $J(A)=\tau_{4h}((\theta A)A)$ so $m_x(J(A))=K_x(A,0)$. For a real mean $f(x)=\mathrm{Re}\, m_x(Y)$ set

$$
 L_A(Y)=\tfrac14[P(J(A)+Y)-P(J(A)-Y)],\qquad
 M(f)=\sup_{A\in\mathcal A,\ K(A)>0}\frac{L_A(Y)}{K(A)} .
$$

The empty word makes the test class nonempty. Formula (1) gives $L_A(Y)=\int K_x(A,0) f(x)\,d\nu$. In particular a mixed null $A$ contributes zero. We claim that
$$
 \boxed{M(f)=\max_{x\in X} f(x).} \tag{2}
$$

Here are details of the localization used for the lower bound. As in [Rubtsov, section 8 and Appendix B](README.md), the global linear span of strict word means is uniformly dense. Indeed products are uniform limits of means obtained by separating the two words in time. Translate the reflected first word into positive time to realize the product error as a pairing between a fixed word vector and a time-translated centered second word vector. The squared norm of the latter is $K_x(B,2t)-|m_x(B)|^2$. It decreases continuously to zero along integer times on compact $X$, hence uniformly by Dini. The first norm is uniformly bounded. Conjugates are reflected translates, the empty word is the unit, and separation gives the claim by Stone–Weierstrass.

We also need **uniform density of the linear span in the same box**. For a finite signed measure annihilating the real parts of all local complex word means, multiplication by $i$ gives both parts. For each label list the integral is real analytic in the strictly ordered sites by the uniform local analytic bounds. It vanishes on the dense local grid and hence throughout the connected strictly ordered domain. It annihilates the global span. Measure representation and separation of closed linear subspaces prove local uniform density. In particular the construction works for differences and sums of real means. Approximating coefficients by rational ones does not change the closure.

For a continuous real bump $b$ supported where $f>\max f-\eta$, nonzero there, choose a word sum $B$ approximating $b$ in mean uniformly. The sections $V_x(\tau_{nh}B)$ approximate $m_x(B)\Omega_x$ in integrated squared norm by (1) or phase convergence. For fixed $n$ local totality in the *mixed* norm approximates that translate by $V_x(A)$ in integrated squared norm. Consequently $K_x(A,0)$ approximates $|b|^2$ in $L^1(\nu)$, since the difference of squared norms costs at most the norm of the difference times the sum of the norms in integrated $L^2$. Full support gives $\int |b|^2>0$. Taking the quotient and then $\eta\downarrow0$ proves (2). No uniform lower bound on bump probabilities is needed.

## Signed comparison requiring no division

For a fixed $f$, $M(f)\le a$ holds exactly when for every $A,C_-\in\mathcal A$ and every rational $\epsilon>0$ there exists $C_+\in\mathcal A$ such that

$$
 K(J(A)+Y+DC_+)-K(J(A)-Y+DC_-)-4aK(A)<\epsilon . \tag{3}
$$

Indeed take the infimum in the plus term first, then the infimum in the minus term on the other side. Conversely use a plus approximant within $\epsilon$ of its infimum. This argument includes null $A$. Simultaneously minimizing the difference over both signs would be incorrect.

All large shifts in the proof of (1)–(2) disappear from (3). For the spectral tests of [section 2](2-fibers.md), translate each reflected product by $4h$. Its earliest time exceeds $h$ and its latest is below $8h$. The same holds for $J(A)$, the local mean markers and the correction words (up to harmless boundary conventions). The final reflected products are inside $(-8h,8h)$, with bounded spatial coordinates. Each term has strictly distinct times. The number and positions of insertions and the coefficients need no common bound. This is a restriction on spacetime support only.

For clarity one can now treat real means as formal labels. Their order unit norm is $\max(M(f),M(-f))$ by (2). Quotient by zero norm and complete over the reals. The resulting ordered space with unit is isometric to $C(X,\mathbb R)$ with its pointwise order. Indeed positivity is $M(-f)\le0$ and is recovered by continuity on the completion. Positive normalized functionals are probabilities by representation, and their extreme points are exactly the point evaluations. A probability that is not a point mass can be split on a set of mass strictly between zero and one. This recovers the space of signatures and the mixed law up to the label-preserving identification. The unmarked data need not pick out one of these points.
