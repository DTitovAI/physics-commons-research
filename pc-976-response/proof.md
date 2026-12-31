# Boundary count, the weak-field test and the data it needs

[Guide and citations](README.md) · [Exact obstruction](response.md) · [Calibrations](choice.md) · [Rigidity](sides.md)

## Comparison with earlier work

[Dougan and Mason, Phys. Rev. Lett. 67, 2119 (1991)](https://doi.org/10.1103/PhysRevLett.67.2119) already obtained the standard round-sphere values and the correct linearized limit for their quasi-local constructions. See also [Szabados, §8.2.4](https://doi.org/10.12942/lrr-2009-4). Those two checks alone carry no priority claim here. The question in Theorem E is what information the specified seven readings retain for the calibration of #14293, in supplied frames. The weak-field correction in Theorem W addresses that loss of information. It does not establish a unique physical prescription for arbitrary surfaces.

## 1. Setting and previously established input

Use $G=c=1$, signature $(-+++)$, a connected smooth compact oriented spacelike spin filling $(\Omega,g,K)$, and its smooth connected boundary $S$ of area $4\pi R^2$. Use its **induced** spin lift throughout. In the filling frame $n$ is the future unit normal, $\nu$ the outward conormal identified with its dual, $K_{ij}=\langle\nabla_i n,e_j\rangle$, $h_{ab}=\langle\nabla_a\nu,e_b\rangle$, $H=\operatorname{tr}h$, $L=\operatorname{tr}_S K$, $Z_a=K_{a\nu}$. Other smooth prescribed future normal observers are allowed by a boost. We do not minimize over these observers. Put
$$
 \mu=\tfrac12(\operatorname{Scal}_g+(\operatorname{tr}K)^2-|K|^2),
 \qquad j=\operatorname{div}(K-(\operatorname{tr}K)g).
$$
Assume $\mu\ge |j|$ when imposing the dominant energy condition (DEC).

Recall [P, §§2–4](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). For Hermitian Pauli matrices, $\Gamma=\sigma_\nu$, $c_a=-\Gamma\sigma_a$, the tangential Sen derivative and contraction are
$$
 \mathcal A_a=\nabla^S_a+\tfrac12(h_{ab}c_b+K_{ab}\sigma_b+Z_a\Gamma),
 \qquad F=c_a\mathcal A_a=D_S-HI/2-L\Gamma/2+\sigma(Z)/2 .
$$
Use the area-average inner product. The closed surface operator $F$ is self-adjoint elliptic. Use the reference $F_*=D_S+\Gamma/R$ and the strict projections $P_*=[F_*<0]$, $P_t=[F<t]$. The pairs differ by compact operators because their leading symbols agree. Define
$$
 i(t)=\operatorname{ind}(P_*:\operatorname{ran}P_t\to\operatorname{ran}P_*),
 \quad \alpha_j=\inf\{t:i(t)\ge j\},
 \quad i_{\le}=i(0)+\dim\ker F.
$$
All labels are counted with multiplicity. Put $u_j=R\alpha_j$, $v_j=\sqrt2 R\,s_j(\mathcal A)$ for $j=1,2$, with singular values in increasing order. In particular
$$
 \|F\psi\|^2\le 2\|\mathcal A\psi\|^2
 \quad\Longrightarrow\quad R\,s_j(F)\le v_j .
 \tag{1}
$$
The singular values need not follow the signed labels away from the central cluster.

**Operator lemma (P).** Under DEC, $i(0)\le0$ and $i_{\le}\le2$. If $i_{\le}\ge j>0$ then the filling carries at least $j$ independent Sen-parallel spinors. For strict DEC somewhere, $i_{\le}\le0$. On the bounded part of a compactly supported spacelike Minkowski graph with ambient spin lift, $i(0)=0$, $\dim\ker F=2$.

Here are the proof ingredients to specify precisely what is used. Write $\mathcal D_i=\nabla_i^g+K_{ij}\sigma_j/2$, $D^K=\sigma_i\mathcal D_i$. The integrated identity with ordinary, unnormalized measures is
$$
 \int_S\psi^\dagger F\psi\,dS=
 \int_\Omega\left(|\mathcal D\psi|^2-|D^K\psi|^2+
 \tfrac12\psi^\dagger(\mu I+\sigma(j))\psi\right)dV .
 \tag{2}
$$
It follows by taking the divergence of the real pairing with $\mathcal D_i-\sigma_i D^K$. For the allowed trace $F<t$ the index of the elliptic boundary problem for $D^K$ is $i(t)$. Indeed at the reference one can deform $K$ to zero in the bulk. The Green pairing with $\Gamma$ vanishes on harmonic traces, whereas its compression to each sign space of $F_*$ has the strict sign of that space by $\{\Gamma,F_*\}=2I/R$. The kernel and adjoint kernel then have zero trace and the same dimension. Transport between spectral gaps preserves the index, and changing a finite trace space changes it by its signed dimension. P §3 details the Sobolev-domain identification and adjoint condition.

At a nonpositive cut all solutions are parallel by (2), so evaluation at one point bounds the kernel dimension by two. At the strict negative cut or with strict DEC somewhere the kernel vanishes. This proves the inequalities. On the bounded graph the two constant ambient spinors give a kernel of dimension at least two for $F$. For the opposite inequality on the strict index, periodize the graph far away on a large torus with an antiperiodic spin direction. On the connected exterior the reversed operator with nonpositive allowed trace has index $-i(0)$ by complementary projections. No parallel spinor survives the antiperiodic loop. Hence $i(0)\ge0$, and the inclusive bound proves exact multiplicity. A smooth normal boost acts by a determinant-one spin transformation $T$ with $T^\dagger F_{\rm new}T=F$ in the paired bundles. Kernel dimension and both indices are constant along the boost path.

## 2. A physical test near flat data

Take any bounded piece as in the graph lemma and any smooth normal observer along its boundary. Vary the initial data and observer smoothly for $t\ge0$ from this reference, with DEC, keeping the topology and lift fixed. We use a common smooth identification of the manifolds. A dot denotes the derivative at zero. Choose a parallel ambient spin frame of unit spin determinant. Write $U_\Omega$ for its columns in local orthonormal spin frames of the background filling, $U$ for the same columns in the supplied boundary observer. Define
$$
 G=\langle U^\dagger U\rangle_S,\quad A=\sqrt{\det G},\quad
 J=\frac{1}{8\pi}\int_\Omega
 U_\Omega^\dagger(\dot\mu I+\sigma(\dot j))U_\Omega\,dV_0,\qquad
 B=(\det G)^{1/4}G^{-1/2}.
$$
The matrices $U^\dagger U$ have determinant one and encode the future unit observers in the common ambient frame. Their mean need not have determinant one. Dividing it by $A$ normalizes its timelike length and $B^\dagger G B=A I$, $\det B=1$. The target weak-field matrix is
$$
 M(t)=t B^\dagger J B+O(t^2).
 \tag{3}
$$
This is the integrated first-order matter four-vector in the rest frame of the normalized mean observer. It is an **additional physical comparison**, with this explicit choice of frame. In particular the leading mass divided by $t$ tends to $\sqrt{\det J}$ independently of the observer, including a null $J$ by continuity. Different constant spin bases in the same mean rest frame only rotate the axes. For an inertial slice and its own observer, $G=I$, and at time symmetry (3) asks for the integral of the first-order proper density. See the historical context in [the guide](README.md).

## 3. Why the determinant is measurable

Use the isolated pair at labels 1 and 2. Let $\Psi=(\psi_1,\psi_2)$ be any orthonormal frame for their joint span in the area-average inner product. For fixed data define
$$
 d=\langle|\det\Psi(x)|\rangle_S,\qquad a=1/d\quad(d>0).
 \tag{4}
$$
The determinant is the value of the invariant alternating spin form on the columns. Changes of local spin frames and of the orthonormal pair preserve its modulus. At each point $|\det\Psi|\le\operatorname{tr}(\Psi^\dagger\Psi)/2$, so $d\le1$. We require separation from labels 0 and 3, allowing the two selected levels to coincide. In the flat situation the pair can be taken to be $UG^{-1/2}$. Thus $d=1/A>0$ with the same value pointwise before averaging.

**Theorem W.** In the polar frame continuing this pair, the signed matrix $M_0$ with eigenvalues $R u_j$ satisfies
$$
 M_0(t)=t G^{-1/2}J G^{-1/2}+O(t^2).
 \tag{5}
$$
Consequently $a M_0$ satisfies (3). The same holds for any response whose two readings in those spectral axes are $R(a u_j+O(|u|^2))$ with a locally bounded remainder, $|u|=\max|u_j|$. At every such flat background the value of any continuous common scalar multiplier that passes (3) is fixed in the following sense. If $M=C(t) M_0+o(t)$ for all these tests then $C(0)=A$.

**Proof.** In fixed spin frames with area-density transport the elliptic family is smooth $H^1\to L^2$. The resolvent on a small circle around zero gives a smooth two-plane and a smooth polar orthonormal frame. Extend the background parallel columns smoothly as bulk trials. Change their boundary frames by the exact spin boost to the supplied observer, using the congruence in §1. Project onto the pair and orthonormalize with the area-average norm. The discarded parts are $O(t)$ in $H^1$, and cross terms vanish by spectral orthogonality. Thus projection changes the integrated quadratic form by $O(t^2)$. At zero the Gram matrix is $G$. In (2) the derivative squares are $O(t^2)$, the background constraints vanish and the material term contributes $4\pi tJ$. The factor $R^2/|S|=1/(4\pi)$ gives (5), by polarization. Smooth frame transport gives $d(t)=1/A+O(t)$, using the determinant product estimate in $L^2$. Equation (1) gives $v_j\ge u_j$ near this reference because DEC and the gap make the two selected levels the two smallest singular values of $RF$. This is also why no residual cutoff affects the first variation.

For the necessity statement we can always arrange $J>0$. On the compact graph use the first Cartesian projection $z$ and $f=\exp(Dz)$ with $D$ large, so $\Delta f>|K|_{\rm op}|df|$ since $|dz|$ has a positive minimum. Use the deformation $g_t=(1-tf)^4g$, $K_t=(1-tf)^2K$ from [Theorem S](sides.md). At zero $\dot\mu=4\Delta f>|\dot j|$. The integrand defining $J$ is positive definite. Hence comparing (5) with (3) forces the stated scalar. This last test varies the boundary metric, as allowed here. The [fixed-metric counterexample](response.md) requires less freedom. $\square$

The conclusion forces the scalar on the flat locus. Away from that locus the determination of a normalization requires other assumptions. Full observer independence at finite field strength does not follow from the first variation.
