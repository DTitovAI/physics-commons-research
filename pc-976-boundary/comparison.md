# Comparison with the one-component energy

All formulas here refer to the [signed construction](proof.md) and to the [fixed earlier paper, equations (1)–(3)](https://github.com/DTitovAI/physics-commons-research/blob/17b3f710bcb89c0347e5388fb3f94de7217231dd/pc-976/proof.md). There are two separate results. On the overlap there is a controlled spectral limit, after the choice of a particular observer. At the boundary of that overlap even the old scalar mass has no continuous extension in the full smooth topology. The obstruction is realized by initial data satisfying the strict energy condition.

## 1. The index and the elimination of one spinor

Assume first $B>0$. Work in the gauge obtained by the boost $f=\log(RB/2)$. Thus $b=RB'/2=1$, $c=RA'/2=R^2 AB/4$, and $Z'=Z+df$. In the unit-area-radius metric let $T$ be the chiral first-order term with this connection. The dimensionless full operator and the old dimensionless levels are
$$
 \mathcal F=RF'=\begin{pmatrix}-c&T^*\\T&-1\end{pmatrix},
 \qquad \rho_j=\lambda_j\big((T^*T-c)/2\big),\quad j=1,2,
$$
where the latter count upwards from the bottom. Both dimensionless sets of numbers give physical readings after multiplication by $R$. For $0<\tau\le1$ put
$$
 W_\tau=\operatorname{diag}(2-\tau,\tau).
$$
Let $\beta_j(\tau)$ be the indexed levels of $W_\tau^{-1/2}\mathcal F W_\tau^{-1/2}$ using the reference prescription of the paper. This is legitimate because the principal symbol is the original one times a **positive constant**. At $\tau=1$ the two levels are the new readings for the specified boosted observer.

For $\beta\ge0$ define the self-adjoint elliptic operator
$$
 S_\tau(\beta)=\frac{T^*T}{1+\tau\beta}-c-(2-\tau)\beta.
$$
Then
$$
 i_\tau(\beta)=\#\{\text{strictly negative eigenvalues of } S_\tau(\beta)\}. \tag{C1}
$$
The left hand side is the relative cut index of the weighted full operator below $\beta$. To prove (C1), subtract $\beta W_\tau$ and first add a constant $M$ to the upper diagonal, large enough to make it strictly positive. The lower diagonal is strictly negative. The reference index at this starting point is zero. Indeed deform the reference to the block operator with these diagonal signs, interpolating the diagonal entries, the off-diagonal zeroth-order term and the positive scalar factor of the principal symbol. The Schur complement is strictly positive throughout so there is no zero crossing. This argument is made after the constant weight congruence. The negative symbol line remains fixed. Now lower $M$ to zero. The kernels correspond exactly under $u\mapsto (u,Tu/(1+\tau\beta))$ before the congruence, and each crossing form is strictly negative on the full kernel since $u=0$ would force both components zero. Equivalently the complement is translated by $M$ so there are just finitely many crossings. Endpoint zeros are omitted on both sides. This proves (C1), including multiplicities.

For dominant-energy fillings positivity from the index lemma and invariance of the zero cut under varying $\tau>0$ give $\rho_j\ge0$. For each $j$ the zero of the $j$-th eigenvalue of $S_\tau(\beta)$ is $\beta_j(\tau)$ and is unique on $\beta\ge0$, since all Rayleigh quotients decrease at rate at least $2-\tau$ and the $j$-th level eventually becomes negative. The identity
$$
 (1+\tau\beta)S_\tau(\beta)=
 T^*T-c-2\beta-\tau\beta\{c-1+(2-\tau)\beta\}
$$
at $\beta=\rho_j$ gives the bound
$$
 |\beta_j(\tau)-\rho_j|\ \le\
 \frac{\tau\rho_j\,\|c-1+(2-\tau)\rho_j\|_\infty}
 {(2-\tau)(1+\tau\rho_j)}.                                      \tag{C2}
$$
This proves convergence without any noncrossing assumption within the pair. The limit is singular in the weight. It asserts no uniformity for changing surface data. At $\tau=1$ the new rule need not agree with the old one. On a round sphere with $c=0$ and $Z'=0$, for instance, $\rho_j=1/2$ and $\beta_j(1)=(\sqrt5-1)/2$. In particular continuity of the new prescription is not continuity of the old prescription in disguise.

## 2. Nonexistence of a continuous extension of the earlier mass

Use the unit round three-hemisphere with equatorial boundary. Fix a smooth function $0\le\chi\le1$ on the hemisphere, specified below, and put
$$
 a_{n,t}=\exp[-n(2-t\chi)],\qquad K_{n,t}=-a_{n,t}g,\qquad
 0\le t\le1,\quad n=1,2,\ldots .
$$
These converge to $K=0$ in every smooth norm, uniformly in $t$, since a derivative of any fixed order costs only a polynomial in $n$ times $e^{-n}$. The constraint density and momentum are
$$
 \mu=3+3a_{n,t}^2,\qquad j=2\,d a_{n,t}.
$$
The constraint is strict for all sufficiently large $n$. For actual ambient metrics use $-d\tau^2+\exp(-2a_{n,t}(x)\tau)g$ in a time collar. The hemisphere metric and the smooth function extend across the equator. The metrics converge smoothly on a compact collar to the static round product whose Einstein tensor has orthonormal components $(3,-1,-1,-1)$, so strict dominance persists there as well. The natural observers and outward normals at time zero are fixed.

On the equator $R=1$, $Z=H=0$, $A=-2a_{n,t}$ and $B=2a_{n,t}>0$. In the gauge in §1 the old operator is
$$
 L_{n,t}=\tfrac12(T_{n,t}^*T_{n,t}+a_{n,t}^2),\qquad
 T_{n,t}=e^{-nt\chi/2}D^+ e^{nt\chi/2}.
$$
The last identity uses $c_a|_+=\sigma_a|_+$ and the boost law. For $t=0$ the two old eigenvalues and the mass are $(1+e^{-4n})/2$, tending to $1/2$.

For $t=1$ take two stereographic charts centered at the two poles of the **equatorial two-sphere**. The disks $r\le1/2$ in the respective charts are disjoint. Set $\chi=0$ for $r\le1/4$ and $\chi=1$ for $r\ge3/8$ in each disk, with smooth transition, and one elsewhere on the boundary. Extend into the hemisphere with a collar cutoff. In either chart $\omega=\Omega^2|dx|^2$, $\Omega=2/(1+r^2)$. There is a local plus solution $D^+ w=0$ with $|w|^2=\Omega^{-1}$. Indeed take $\Omega^{-1/2}$ times a constant unit plus spinor under the conformal spin identification, using $D_{\Omega^2 g}(\Omega^{-1/2}w_0)=\Omega^{-3/2}D_g w_0$ in dimension two. Let $\eta$ be one through $3/8$, linear to zero at $1/2$, zero outside. These Lipschitz cutoffs are admissible in the form domain. The two sections
$$
 u=e^{-n\chi/2}\eta w
$$
have disjoint supports, and the derivative of $\eta$ lies where $\chi=1$. For each section,
$$
 \|u\|^2\ge\int_{r\le 1/4}\Omega\,dx\ge 2\pi/17,\qquad
 \|T_{n,1}u\|^2=e^{-n}\int |\nabla_{\rm Eucl}\eta|^2\Omega^{-1}\,dx
       \le (35\pi/8)e^{-n}.
$$
Here $|\nabla\eta|=8$ in the annulus, its Euclidean area is $7\pi/64$, and $\Omega^{-1}\le5/8$. No derivative of the gauge factor enters that annulus estimate. Orthogonality of the supports makes the same Rayleigh bound valid on their entire span. The two lowest values therefore satisfy
$$
 0\le \rho_1\le\rho_2\le\frac12\left(\frac{595}{16}e^{-n}+e^{-2n}\right). \tag{C3}
$$
The mass tends to zero. For each fixed $n$ the mass is continuous in $t$ by regular elliptic perturbation. Choosing $t_n$ by the intermediate value theorem realizes **every limiting mass in $[0,1/2]$** on sequences tending to exactly the same data. This supplies an included interval, without a claim that it exhausts all possible limits. Rescaling the metric and second form to area radius $R$ multiplies these masses by $R$.

For comparison, in the fixed time-normal frame the full signed operator is $D_\omega+a_{n,t}\Gamma$. Its perturbation norm from $D_\omega$ is at most $e^{-n}$. The two indexed levels therefore both lie in $[1-e^{-n},1+e^{-n}]$ for large $n$, uniformly in $t$. This follows by the round gap and the spectral perturbation bound along the segment to $D_\omega$. In particular the new mass tends to one for all the above paths. The boost in §1 is unbounded along these paths, so the fixed-observer conclusion must not be read as a uniform claim about changing observers.

The obstruction concerns adding boundary values to a prescription while retaining **all** its former values. The estimates on its original strict domain remain valid. A construction changing the interior rule, such as the full signed prescription, can avoid this obstruction.
