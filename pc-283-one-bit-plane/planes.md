# Removing the Schmidt-axis alignment condition

Denis Titov · Independent researcher · [PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

**Plane theorem.** Fix any one two-dimensional linear subspace of Alice's Bloch space before the experiment. For every known pure state with $1/2\le p\le63/100$, a single one-bit protocol works for all its Alice axes in that plane and all Bob axes. Combined with [Pirinen's all-settings theorem for the upper range](https://github.com/OpenRSI-Foundation/physics-commons/issues/242), this gives the same plane result for **every known two-qubit density operator**. Dependence on that external result is confined to the upper range. One may allow binary POVMs on Bob and binary POVMs with Alice's effect vectors in that plane.

The positive-width result in [proof.md](proof.md) concerns a plane containing the Schmidt axis. Here the plane is arbitrary and the width may be zero.

## A lower-bias state and a different Bob observable

Work in Schmidt coordinates, rotating the chosen measurement plane along with Alice's basis. Assume $0\le c<1$ and put $b=cZ$. Choose an orthonormal basis $e_1,e_2$ of the plane with $c'=b\cdot e_1\ge0$, $b\cdot e_2=0$. If the projected vector vanishes choose either basis. Put $s=\sqrt{1-c^2}$, $s'=\sqrt{1-c'^2}$ and $t_j=T e_j$. From $T^*T=s^2 I+bb^*$ and $Tb=b$,
$$
 b\cdot t_1=c',\quad \|t_1\|^2=s^2+c'^2,\quad
 t_2\perp b,t_1,\quad\|t_2\|=s .
$$
Define three mutually orthogonal vectors
$$
 r=\frac{b-c't_1}{s'^2},\qquad
 A=\frac{t_1-c'b}{s'^2},\qquad B=\frac{t_2}{s'}.
$$
Then $\|A\|=\|B\|=s/s'$, $\|r\|^2=1-(s/s')^2$. In particular $b=r+c'A$ and $t_1=A+c'r$.

For $x=x_1 e_1+x_2 e_2$, the conditional Bloch vectors are
$$
 n_a=\frac{b+a(x_1 t_1+x_2 t_2)}{1+a c'x_1}
     = r + A\,\frac{c'+a x_1}{1+a c'x_1}
          + B\,\frac{a s' x_2}{1+a c'x_1} .
$$
The two scalar fractions are the axial and first transverse components of Bob's conditional state for a different Schmidt pair, of bias $c'$ with Alice axis $(x_2,0,x_1)$. The outcome probabilities $(1+a c'x_1)/2$ agree. The new state and axes use one fixed meridian. As $0\le c'\le c$, [the belt construction](proof.md) suffices for the entire lower range. At $c'=0$ omit both baseline branches, set $R=\delta=0$, and use the angular protocol off the null set $r_{\rm radial}=0$. The same check covers $c'=0$ and the exact planar density. This also handles the Bell endpoint.

For Bob's given $y$, use the effective binary observable on that auxiliary qubit
$$
 (r\cdot y)I+(A\cdot y)\sigma_z+(B\cdot y)\sigma_x .
$$
It can be sampled using a binary projective measurement with probability $q=\sqrt{(A\cdot y)^2+(B\cdot y)^2}$ and constant signs with probabilities $(1-q\pm r\cdot y)/2$. Indeed $q+|r\cdot y|\le1$ by orthogonality and Cauchy-Schwarz, including $r=0$. In the projective branch Bob uses the normalized Pauli direction just specified. Skip that branch when $q=0$. The choice depends only on his input and known data, so Alice's protocol sends exactly the same message without knowing it. Conditioned on either Alice outcome the resulting mean is $n_a\cdot y$ exactly. This is why an arbitrary tilt of the measurement plane costs no extra bit.

## Scope of the extension

Without invoking any additional simulation the argument works whenever the projected bias $c'$ is at most $13/50$, even if $c$ itself is larger. For $c'>13/50$ use the upper-range theorem cited above on the original state, or on the auxiliary state. The product endpoint is local. For any given mixed state, sample an eigenstate from a fixed spectral decomposition using shared randomness independent of settings. Rotate settings into its Schmidt bases and apply the pure protocol with the image of the same physical Alice plane. Linearity of the Born probabilities gives the assertion. Binary qubit effects are simulated by measuring their eigenbasis and applying local randomized postprocessing according to their two eigenvalues. Scalar effects need only a local coin.

In particular a finite one-bit violation in the question would need Alice Bloch axes spanning all three dimensions. This does not impose any new condition on Bob's axes. The decoder after the tilt can use scalar branches, and the protocol may depend on the fixed plane. A different plane for each Alice setting would change the shared resources and is not allowed in this argument.
