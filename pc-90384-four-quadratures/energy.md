# Energy, an irrational example and the remaining gap

Use the notation of [the proof](proof.md). Write $E(f)=\|Qf\|^2+\|Pf\|^2$. Fix a real even unit bump $\eta\in C_c^\infty(-1,1)$, for example the normalized function proportional to $\exp(-1/(1-4x^2))$ for $|x|<1/2$ and zero elsewhere. Write $C_\eta=\int|\eta'|^2$. Set
$$
 Z\psi(t,u)=w^{-1}\eta(t/w)\eta(u/w).
$$
In this representation $P=-i\ell^{-1}\partial_t$ and $Q=\ell t+i\ell^{-1}\partial_u$ on the seed by Fourier series. The real and imaginary terms in $Q$ have zero real cross term, so
$$
 E(\psi)\le\ell^2 w^2+\frac{2C_\eta}{\ell^2w^2}.
$$
For different $n,m$ all energy cross terms of $\psi_n,\psi_m$ vanish. Indeed, use any one of the integer directions and rotate it to position. In this representation both original $Q,P$ are linear combinations of multiplication and differentiation. Each transformed packet is Schwartz, and these local operators preserve its closed support. The supports are disjoint by §1 of the proof.

Conjugation by $W_{n\lambda s}$ shifts the pair $Q,P$ by $\ell n\lambda(-s_2,s_1)$ in the expectation of the displaced state. The weights $|c_{\sigma,n}|^2$ have mean index zero and second moment $(9^d-1)/16$, since the independent digits have weights $1/4,1/2,1/4$. Thus the energy before pullback is exactly $E(\psi)+\ell^2\lambda^2|s|^2(9^d-1)/16$ for every sign choice. For each of the original states,
$$
 E(U f_\sigma)\le \|S\|_{\rm op}^2
 \left(\ell^2w^2+\frac{2C_\eta}{\ell^2w^2}
       +\ell^2\lambda^2|s|^2\frac{9^d-1}{16}\right).
$$
Here the matrix norm bounds the action on the two-component vector of $Q,P$ images. For fixed directions the budget is $O(9^d)$. The states are allowed to depend on $d$.

## Test family in the problem note

Take $R=\{(1,0)^t,(1,1)^t,(0,1)^t\}$ and $s=(1,\pi)^t$. With $d=1$ we have $S=I$, $D_-=1$, $D_+=\pi$, $\lambda=1/(4\pi)$ and $w=1/(32\pi)$. This gives finite-energy partners at slopes $0,1,\infty,\pi$ despite the transcendental cross ratio. No finite truncation in Hermite modes is used.

## What is still open

For example, at slopes $0,1,\infty,\pi,\pi^2$ no four can simultaneously be sent to integer directions. With $z=\pi$ one choice of cross ratio for each four-subset, up to permutations, gives $z,z^2,z,z+1,1+1/z$. These are all irrational. The cross ratios of four rational projective lines are rational. This family is outside the hypothesis. That does not prove it determines the state.

Multiplying by the cosine factor again along a distinct line need not preserve the first multiplier identity. In the first extra quadrature representation the second modulation acts by translations as well as phases. Thus the common modulus argument cannot simply be repeated while keeping the seed fixed. [A no-go result for a freely varying seed](barrier.md) makes this obstruction precise for any two fixed finite Weyl sums. The general existence assertion for arbitrary finite sets remains unresolved here.
