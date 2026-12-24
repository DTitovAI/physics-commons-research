# 4. Which traceless tests annihilate the free stress?

Work on all smooth compactly supported symmetric traceless complex matrix tests $f$ in the **open** positive Euclidean half-space. Use the time reflection, index reflection and complex conjugation from section 2. Write $B_M$ for the free Maxwell form at unit scale, with $d$ independent colors and the ordinary translation stress. Normal ordering removes any constant. There are no coincident points in this form.

**Claim.** $B_M(f,f)=0$ if and only if $f=Kv$ for a unique compact smooth positive-time vector $v$. The support of $v$ lies in the closed convex hull of the support of $f$.

## The kernel and its normalization

Set $z=x-y,\ n=z/|z|,\ I_n=1-2nn^t$ and
$$
 \mathcal I_{ij,kl}=\tfrac12((I_n)_{ik}(I_n)_{jl}+(I_n)_{il}(I_n)_{jk})
                   -\tfrac14\delta_{ij}\delta_{kl}.
$$
For $P_{ij}=\delta_{ij}\Delta-\partial_i\partial_j$, put
$$
 \mathcal P_{ij,kl}=\tfrac12(P_{ik}P_{jl}+P_{il}P_{jk})-\tfrac13 P_{ij}P_{kl}.
$$
Off zero the free kernel is
$$
 C^M_{ij,kl}(z)=\frac{4d}{\pi^4}\frac{\mathcal I_{ij,kl}}{|z|^8}
                =\frac{d}{80\pi^4}\mathcal P_{ij,kl}|z|^{-4}.
$$
Here are direct checks. In the free Wick contraction of $F_{ia}F_{ja}-\delta_{ij}F^2/4$ the two curvature propagators implement conjugation by $I_n$ on the second traceless tensor. With that conjugation removed the bilinear form is rotationally invariant on traceless symmetric tensors, hence proportional to the tensor identity there (the two possible isotropic contractions are the trace product and full contraction). At $z=e$, the $12,12$ entry is $2d/\pi^4$ for two distinct spatial indices, since the remaining two axes each contribute one contraction. This fixes the first constant.

For the differential identity, at unit radius put $S_{ij}=-48\delta_{ij}+384n_i n_j$. Then
$$
 P_{ij}P_{kl}|z|^{-4}=192\delta_{ij}\delta_{kl}-\delta_{ij}S_{kl}-\delta_{kl}S_{ij}
 +24\sum_3\delta\delta-192\sum_6\delta nn+1920 n_i n_j n_k n_l .
$$
The sums run over three pairings and six choices of one pair. This follows by differentiating the power and using $\Delta |z|^{-4}=8|z|^{-6}$. In the combination $\mathcal P$ the result is $320\mathcal I$ at unit radius. Homogeneity restores the radial factor. The independent [entry check](maxwell.py) evaluates all 256 ordered entries at $e$. The familiar tensor and spectral decompositions have a broad literature, including [Osborn and Petkos](https://arxiv.org/abs/hep-th/9307010) and [Karateev](https://arxiv.org/abs/2012.08538).

## Positivity on a timelike open set

For $t>0$ write
$$
 D_s(t,\mathbf x)=\int\frac{d^3p}{(2\pi)^3\,2E}
            e^{-Et+i\mathbf p\cdot\mathbf x},\qquad E=\sqrt{s+|\mathbf p|^2}.
$$
For $j=0,2$,
$$
 \int_0^\infty s^j D_s(z)\,ds=
 \frac{4^j j!(j+1)!}{\pi^2}|z|^{-4-2j}.
$$
Indeed the heat representation integrates
$(4\pi t')^{-2}\exp[-s t'-|z|^2/(4t')]$ in $t'>0$. Integrate first in $s$, then substitute $|z|^2/(4t')$. The heat representation follows by spatial Gaussian transformation and the elementary one-dimensional heat resolvent. The reflected support has a strictly positive time separation, so all polynomial derivatives used here are integrable.

In the reflection integral choose $z=y-Rx$ for positive-time $x,y$. Put $q=(i\mathbf p,-E)$ in space-time order, $s=q^t q>0$. Define $U$ to be the complex four by three matrix
$$
 U=\begin{pmatrix}I_3+\mathbf p\mathbf p^t/(\sqrt s(E+\sqrt s))\\ i\mathbf p^t/\sqrt s\end{pmatrix}.
$$
Then $U^tU=I_3,\ U^t q=0,\ UU^t=I-qq^t/s$ and $RU=\bar U$. Use ordinary transpose in these identities. Write $\widehat f(q)=\int e^{q^t x} f(x)d^4x$. The symbol of $P$ is $sUU^t$. The two reflected indices convert $U$ to $\bar U$ and $-Rq=\bar q$. Consequently
$$
 B_M(f,f)=\frac{d}{80\pi^2}
 \int_{s>0}\frac{ds\,d^3p}{(2\pi)^3\,2E}
 s^2\,\big\|\operatorname{tf}_3(U^t\widehat f(q) U)\big\|_{\rm HS}^2 .
$$
Here $\operatorname{tf}_3$ subtracts one third of the trace times $I_3$. The norm is Hermitian. The apparent small-$s$ denominators are removable in the contracted polynomial expression before integration. Equivalently $s^2\|U\|^4$ has polynomial growth bounded by a constant times $E^4$.

If the form vanishes, continuity gives zero transverse traceless block for every $s>0,\mathbf p$. Thus the polynomial symbol $\mathcal P(q)$ annihilates $\widehat f(q)$ there. Each resulting component is entire in four complex variables because $f$ has compact support. Precompose with the diagonal complex change $(p,E)\mapsto(i\mathbf p,-E)$ and use the identity theorem on a real open box in $E>|\mathbf p|$. This proves vanishing everywhere, including on the full real Fourier slice $q=i\xi$. No division on the complex null cone was used.

## Recovering the vector without losing support

For real $\xi\ne0$ set
$$
 K_\xi v=(\xi v^t+v\xi^t)/2-I(\xi\cdot v)/4.
$$
On traceless symmetric matrices the adjoint is $f\mapsto f\xi$. Hence
$K_\xi^*K_\xi=|\xi|^2 I/2+\xi\xi^t/4$.
The symbol $\mathcal P(i\xi)$ divided by $|\xi|^4$ projects onto the traceless symmetric block in $\xi^\perp$. Its kernel on four-dimensional traceless matrices equals $\operatorname{im} K_\xi$: inclusion is direct, and the dimensions are $9-5=4$ and $4$.

With the positive-exponent Fourier convention above use
$$
 \widehat v(i\xi)=i(K_\xi^*K_\xi)^{-1}\widehat f(i\xi)\xi .
$$
The right side is $O(1/|\xi|)$ near zero and rapidly decreasing at infinity. It and all its polynomial multiples are integrable. Fourier inversion gives a smooth vector tending to zero at infinity, with $Kv=f$ by the $-i\xi$ derivative symbol. Equality holds as functions since the transforms agree almost everywhere, so there is no term at zero frequency.

Outside the support of $f$ the conformal Killing equation gives, with $\sigma=\mathrm{div}\,v/4$,
$$
 \partial_i\partial_j v_k=\delta_{jk}\partial_i\sigma+\delta_{ik}\partial_j\sigma-\delta_{ij}\partial_k\sigma .
$$
Taking divergence in $k$ gives $2\partial_i\partial_j\sigma=-\delta_{ij}\Delta\sigma$. Tracing shows $\Delta\sigma=0$, hence the Hessian vanishes. On the unbounded component $v$ is a polynomial of degree at most two. Decay forces this polynomial to vanish, as that component contains the exterior of a ball. All points outside the closed convex hull are in that component by a separating ray. This proves the support claim, including strict positive time. The same polynomial argument on all of space gives uniqueness. Conversely every such $Kv$ has zero Maxwell form by section 2.

The result classifies linear smearings of the specified tensor in this test space. It says nothing about an arbitrary observable of a free or generalized free theory.
