# Robust certification of an arbitrary gate with fixed pairings

Denis Titov · Independent researcher

## 1. Claim

Let $U$ be any $N$-qubit unitary, $N\ge2$, and $d=2^N$. Set
$$
 |\phi\rangle=d^{-1/2}\sum_{a=0}^{d-1}|a,a\rangle,\qquad
 |u\rangle=(I\otimes U)|\phi\rangle.
$$
Take Choi states normalized to trace one and fidelity with a pure vector to mean squared overlap. The network below uses two layers of independently prepared links, an identity bypass and a gate route. Let $\epsilon$ be the worst total-variation distance from the ideal joint output law per tested setting (including all station and repeater outcomes).

**Theorem.** There exist a tensor product $\mathcal I$ of input channels from abstract qubits to physical ports and a tensor product $\mathcal O$ of output channels back to qubits. These are fixed by the reference construction below, independently of the unknown gate $\mathcal E$. Put
$$
 J_0=J(\mathcal O\circ\mathcal I),\qquad
 J_1=J(\mathcal O\circ\mathcal E\circ\mathcal I).
$$
For one common choice $U_\sigma=U$ or $\overline U$ in the computational basis,
$$
 \langle\phi|J_0|\phi\rangle\ge1-g_N(\epsilon),\qquad
 \langle u_\sigma|J_1|u_\sigma\rangle\ge1-g_N(\epsilon),\qquad
 g_N(\epsilon)=\min\{1,100000\,N(N^2+2^N)\epsilon\}.                       \tag{1}
$$
The bound is uniform in all untrusted finite dimensions. In fact replace $N^2+2^N$ by $s^2+w$ in (1) with the target-dependent quantities defined below. The constants are conservative. For the square-root convention for fidelity the same lower bound suffices.

## 2. Wiring and measurements

For each $i$, independent sources distribute $\rho_{A_i C_i}$ and $\tau_{D_i B_i}$. The full source state is their tensor product. The physical channel on the $C$ ports acts before the repeaters on the gate route. On the reference route the ports go directly to the repeaters. Each fixed repeater $i$ performs a four-outcome POVM on the port and $D_i$, returning signs $b_{ix}, b_{iz}$. Pad physical port spaces by direct sums if necessary, with a fixed bypass inclusion. Everything said about the bypass then includes that inclusion. The operation need not preserve its support.

* Leaf $A_i$ has three binary settings denoted $X_i,Y_i,Z_i$. Each $B_i$ has two binary settings $B_{i+}, B_{i-}$ used separately on its own link. There is also **one** alternative joint setting on the $B$ layer with $N$ output signs $h_x,h_{12},\ldots,h_{1N}$. Use it only on the bypass. Its POVM can be arbitrary.
* These are wire and independence assumptions as in the two-layer layout of [Sarkar, Fig. 2](https://arxiv.org/abs/2508.20185). There are no extra calibration connections. Route, external settings and source preparations are independent choices except for the indicated testing schedule. The route is private to the routing operation. In particular $A_i$ and the separate $B_i$ settings mean the same physical measurements on both routes. There is no communication, inter-station shared resource outside the specified links, or side wire carrying data around the gate. The channel and the repeaters have no shared internal state. Fixed local ancillas can be absorbed into the maps. We treat the single-round probability model.
* In the ideal experiment all sources are Bell pairs. The repeaters measure $X\otimes X,Z\otimes Z$ jointly, with the indicated signs. Leaves $A_i$ measure the usual Paulis, with $Y=iXZ$. Leaves $B_i$ measure $(X\pm Z)/\sqrt2$. The extra joint setting measures the GHZ stabilizers $X^{\otimes N}$ and $Z_1 Z_j$ for $j>1$. These prescriptions define all target distributions, for either route. Denote the ideal Pauli matrices by $\sigma_p$ when needed.

Define the two virtual output observables
$$
 T_{ix}=(B_{i+}+B_{i-})/\sqrt2,\qquad
 T_{iz}=(B_{i+}-B_{i-})/\sqrt2 .
$$
A correlation with $T$ is a linear combination of expectations in two distinct settings. On the bypass test
$$
 \langle b_{ix}X_i T_{ix}\rangle,\qquad \langle b_{iz}Z_i T_{iz}\rangle     \tag{2}
$$
with ideal value one each. Include individual $A$ means (ideal zero). Unused settings can be fixed and marginalized.

For each pair $1,j$, let $R$ denote the other sites and put
$$
 Q_x=X_1X_j X_R,\quad Q_z=Z_1 Z_j,\quad Q_y=Y_1Y_j X_R,\qquad
 X_R=\prod_{i\in R}X_i .
$$
In the joint setting define classical signs
$$
 c_x=h_x\prod_i b_{ix},\qquad c_z=h_{1j}b_{1z}b_{jz},\qquad c_y=-c_xc_z .
$$
Test the three correlations $\langle c_p Q_p\rangle$ (ideal one). Also replace the factor at **one** of the two endpoints by either other axis and test the resulting signed means (ideal zero). The ideal values follow by projecting on the Bell outcomes. The two measured GHZ generators have product $-Y_1Y_j X_R$, and the conditional external state has the corrected signs above. A one-axis change anticommutes with the original stabilizer. These tests require only linearly many joint calibration contexts. No outcome is postselected.

## 3. Gate test

For each site $i$ and $p=x,z$ form the Hermitian reflection on the abstract input references
$$
 R_{ip}=(U^\dagger \sigma_{ip} U)^T
   =\sum_a r_{ip,a} P_a,\qquad r_{ip,a}=d^{-1}\operatorname{tr}(P_a R_{ip}),
$$
where $P_a$ runs over Pauli words including identity. All coefficients are real and $\sum_a r_{ip,a}^2=1$. Let $s$ be the maximum, over these $2N$ expansions, of the size of the union of the supports of their nonzero words. Let $w=\max_{ip}\sum_a|r_{ip,a}|$. Then $1\le s\le N$ and $1\le w\le2^s$. For identity take $s=w=1$.

Use the same coefficients on the measured $A$ words (identity means marginalizing), writing the formal polynomial as $M_{ip}$. Test
$$
                 \langle M_{ip}\, b_{ip} T_{ip}\rangle .                  \tag{3}
$$
Include the two settings per nonzero word implementing the sum. The target value is one since the product of $R_{ip}$ and the corresponding corrected output Pauli fixes $|u\rangle$. The Bell result signs implement exactly that correction in the moment. This tests the two generators at each output and requires no measurement of output $Y$. On the bypass, (3) for the identity is already (2).

Changing every input $Y$ to $-Y$ in the abstract expansion replaces $R_{ip}$ by $\overline{R_{ip}}$ because the output axes are real. These are exactly the required operators for $\overline U$. The joint $+1$ eigenspace of $R_{ip}\otimes\sigma_{ip}$ is one dimensional, by conjugation of the Bell stabilizers by $I\otimes U$. Thus even phases inside an entangling gate are tested, up to overall phase and one common conjugation. The [proof](proof.md) establishes the noise and interface statements. [Examples and limits](cost.md) discuss measurement counts and tightness.
