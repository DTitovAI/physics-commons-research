# One bit on a full belt of Alice directions

Denis Titov · Independent researcher · [PC-283](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

## Statement

For the known pure state $\sqrt p\,|00\rangle+\sqrt{1-p}\,|11\rangle$, put $c=2p-1$. Fix any one meridian plane through the Schmidt axis. For
$$
 0<c\le13/50,\qquad R=\min\{1/10,c^{1/3}/2\},\qquad \delta=R/500 ,
$$
there is a single shared-randomness protocol for that state and plane, using one classical bit from Alice to Bob, valid for **every** binary projective measurement of Bob and **all** Alice axes whose absolute normal component relative to the plane is at most $\delta$. Thus even at $p$ arbitrarily close to $1/2$ from above we get a full real circle and a band with nonempty interior. The width is conservative and tends to zero. A different meridian may require a different shared law. The theorem does not simulate the union over meridians with one law.

The [plane extension](planes.md) removes the alignment condition for zero-width planes and gives a mixed-state corollary. For $p\ge63/100$, Pirinen's [all-settings result](https://github.com/OpenRSI-Foundation/physics-commons/issues/242) already covers this domain and more. [Zhang and Cui, review #1792](https://github.com/OpenRSI-Foundation/physics-commons/issues/1792) also report an extension to $p\ge629/1000$. The construction below covers the restricted geometry on its own through $63/100$. Its interest is the remaining range below $629/1000$. The highest level of verification here is a written proof with a finite integer certificate for the key cut inequality. The fully unrestricted problem remains open here.

## 1. Sampling a hidden direction

It suffices to take the meridian to be the first and third coordinates by opposite rotations of Alice and Bob about the Schmidt axis. Write $Z=(0,0,1)$, $T=\operatorname{diag}(\sqrt{1-c^2},-\sqrt{1-c^2},1)$ and let $x,y$ denote their unit measurement axes. For Alice result $a=\pm1$, the Born probability and conditional pure Bloch vector obey
$$
 P_a=(1+a c x_z)/2,\qquad P_a n_a=(c Z+aTx)/2 .
$$
These follow by expanding in the Pauli basis. For $w$ on the sphere with uniform probability measure $d\sigma$, use the direction construction of [Renner and Quintino](https://arxiv.org/abs/2207.12457). The outcome-weighted densities $4P_a(n_a\cdot w)_+$ sum to
$$
 f_x(w)=4c(w_z)_+ + 2(|x\cdot Tw|-c|w_z|)_+ .
$$
If Alice can select $w$ with density $f_x$ from two shared offers, she transmits its index and samples $a$ proportionally to those two outcome densities. Bob returns $\operatorname{sgn}(w\cdot y)$. The selected direction is absolutely continuous. For every fixed $y$, ties are null, and
$4\int(n\cdot w)_+\operatorname{sgn}(w\cdot y)\,d\sigma=n\cdot y$
by antipodal symmetry and $\int w \operatorname{sgn}(w\cdot y)d\sigma=y/2$. This gives all four probabilities. A deterministic projective measurement can use any fixed allowed setting and overwrite that party's output, by the marginal property.

Change variables to $u=Tw/\|Tw\|$. The inverse normalizes $T^{-1}u$, with surface Jacobian $|\det T^{-1}|/\|T^{-1}u\|^3$ (take the scalar triple product with the two tangent derivatives). Hence the law relative to the uniform probability of $u$ splits into
$$
 b(u)=4c\, k(u)(u_z)_+,\quad
 h_x(u)=2 k(u)(|x\cdot u|-c|u_z|)_+,\quad
 k(u)=\frac{1-c^2}{(1-c^2u_z^2)^2}.
$$
The masses are $c$ and $1-c$. Write
$$
 u=(\xi r\sin t,\ v,\ \xi r\cos t),\qquad
 r=\sqrt{1-v^2}.
$$
Under uniform area the variables $t\in[0,\pi)$, $v\in[-1,1]$ and $\xi\in\{-1,1\}$ are independent and uniform. A shared offer of $u$ represents the corresponding $w$.

## 2. Paying for the exceptional caps

Set $C=\{r<R\}$, $O=C^c$, $c_o=\int_O b\,d\sigma$, and $m_x=\int_C h_x\,d\sigma$. On $C$ the common envelope
$E=2 k(u)(r+\delta){\bf1}_C$ dominates $h_x{\bf1}_C$. Write $e=\int E\,d\sigma$.
We have $k\le1.1$, $\sigma(C)=1-\sqrt{1-R^2}\le0.51R^2$, so
$$
 m_x\le e\le1.13R^3,\qquad c_o\ge (1-2.244R^3)c\ge0.997c.
$$
Since $R^3\le c/8$, this gives $e<c_o$. Put $B=b{\bf1}_O/c_o$. The following branch and offer laws do not depend on $x$.

* With mass $c-e$, use the density $(b-eB)/(c-e)$ for both slots.
* With mass $e$, offer independent draws from $E/e$ and $B$. Keep the first with probability $h_x/E$ evaluated there, else use the second.
* With mass $1-c$, use the pair law of Section 3 to select a point of $O$ with target density
$$
 H_x=(h_x{\bf1}_O+m_x B)/(1-c).
$$

The second branch contributes $h_x{\bf1}_C+(e-m_x)B$. Adding all three gives $b+h_x$ exactly. The shared branch choice costs no message.

## 3. The correlated offers outside the caps

Partition $[0,\pi)$ into eight equal half-open sectors indexed cyclically. Choose a uniform sector and a second sector offset by a uniformly random member of $\{3,4,5\}$ modulo eight. Draw independently within the two respective sectors using the following prescription. Draw $t$ uniformly, then draw $(v,\xi)$ with density $r k{\bf1}_O/K_o(t)$ relative to their independent uniform law, where
$$
 K_o(t)=\int_O r k\,dv/2,\qquad
 K(t)=\int_{-1}^1 r k\,dv/2
 =\frac{\pi(1-c^2)}{4(1-c^2\cos^2 t)^{3/2}} .
$$
In the first integral $O$ restricts $v$. For the second identity put $v=\cos q$ and differentiate $\int_0^\pi(1-a\sin^2 q)^{-1}dq=\pi/\sqrt{1-a}$ in $a=c^2\cos^2t$. The elementary integral follows by the tangent substitution.

Denote the one-slot proposal law by $\nu$ and the pair law by $Q$. On its support the desired density relative to $\nu$ is
$$
 D_x=\frac{2K_o(t)}{1-c}
 \left[(|x\cdot u|/r-c|\cos t|)_+ + 2c(m_x/c_o)(\xi\cos t)_+\right].
$$
Write the normalized planar projection of $x$ as $(\sin\theta,0,\cos\theta)$. The planar comparison function is
$$
 F(t)=\frac{\pi(1+c)}{2(1-c^2\cos^2 t)^{3/2}}
       (|\cos(t-\theta)|-c|\cos t|)_+.
$$
We claim
$$
 |D_x-F(t)|\le 1/100,\qquad 0\le D_x\le2.                            \tag{A}
$$
Indeed $2K/(1-c)\le2.22$, $K-K_o\le0.561R^3$, and
$\big||x\cdot u|/r-|\cos(t-\theta)|\big|\le\delta^2+\delta/R\le0.002001$.
In the upper direction discard the decrease in $K$ to get an error at most
$2.22(0.002001+2\cdot0.00113/0.997)<0.01$.
In the lower direction discard the nonnegative replacement term and bound the error by $2.22\cdot0.002001+2\cdot0.000561/0.74<0.01$.
For $q=c|\cos t|\le0.26$ one has $(1-q^2)^{3/2}\ge1-3q^2/2\ge1-q$, so $F\le\pi(1+c)/2<1.98$. This proves (A).

## 4. Continuum selection

The [cut certificate](cuts.md) proves the following robust assertion for this offer geometry. For any probability density $D$ relative to $\nu$ satisfying (A), and any Borel set $A$,
$$
 Q(A\times A)\le\int_A D\,d\nu.                                     \tag{B}
$$
The allowed sets may depend on all three coordinates and need not be angular intervals. Applying (B) to the complement gives the matching upper bound. We use the two-offer selection principle as in [Pirinen, Theorem 2](https://github.com/eprnn/one-bit-qubit-simulation/blob/1992892ecb89a3ff29e9c9029e86590bff6f5ee8/editions/pc283-preprint-v2.0.1/paper.pdf).

Here is the argument to make precise the simultaneity in $x$. Partition the compact sphere into Borel cells of diameter tending to zero. Give each pair of cells its $Q$ mass as supply and each output cell its target mass as demand. Each supply may go to either incident output. For every union of output cells, the complement form of (B) says that its demand is at most the total incident supply. Finite max-flow gives a routing. Lift it by using the conditional pair law on each pair cell and the conditional target on each assigned output cell. This gives couplings with exact marginals and output within one cell diameter of a slot. Weak compactness gives an exact coupling since the minimum distance to the two slots is continuous.

These feasible couplings have compact nonempty fibers with closed graph over the compact belt of settings. The required target law varies continuously in total variation by the displayed density formula. One can choose a Borel coupling by successively intersecting a fiber with the first closed ball of radius $2^{-j}$ from a countable dense list of centers that preserves nonemptiness. For a fixed finite history feasibility is a compact projection. The nested intersections shrink to one point. On the pair space take increasing finite partitions generating its Borel sets. Divide the selected coupling mass of the current pair cell with output equal to slot one by the pair mass of that cell (zero if undefined). The limsup of these Borel functions is a jointly Borel choice probability, equal for each fixed $x$ almost surely to the conditional probability by martingale convergence. The other probability selects slot two. This proves the required single protocol for each known state and meridian. It is an existence theorem with continuous randomness, without a finite-time sampling claim.
