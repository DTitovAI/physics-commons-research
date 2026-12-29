# Reduction used in the proof

Here is a derivation for rank three of [Huai-Ming Yu's Theorem 1, §1](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md). The reduction and the complementary local filters are due to Yu in this generality. We include the details so that the change made later in the spectral estimate can be checked separately.

Write $Q=VV^*$ with $V$ an isometry from $\mathbb C^3$. It suffices to lift separability of $I-tQ$ in every orientation from $(d-1)\otimes b$ to $d\otimes b$ for $d\ge6$, $b\ge2$, $t\ge0$. First-factor operators in this argument stand for their tensor products with $I_b$.

Choose unit vectors $u,v$ with $V^*DV=0$ for $D=vu^*$. There are nine scalar linear constraints on a rank-one tensor in $\mathbb C^d\otimes\mathbb C^d$, where the variables are $v$ and $\bar u$. As in the main proof, existence follows from the dimension $2d-2\ge9$ of the projective Segre variety. If the two vectors are proportional, $Q$ is supported on the complement of the row $u$ and the missing identity row is separable.

Otherwise let $h=1-|\langle u,v\rangle|^2>0$. For $J=D+D^*$ and then $J=\mathrm i(D-D^*)$, we have $V^*JV=0$. On the span of $u,v$ the determinant of $J$ is $-h$ by using a basis starting at $u$. Hence the two nonzero eigenvalues are $a,-b_0$ with $a,b_0>0$ and $a b_0=h$.

Take a scalar $z$ equal to $1/b_0$ or $-1/a$ with probabilities $b_0/(a+b_0)$ and $a/(a+b_0)$, respectively. Its mean vanishes and its second moment is $1/h$. For either value, $F=I+zJ$ is positive semidefinite of local rank $d-1$. Factor $F=C^* C$ with $d-1$ local rows. Since $V^* F V=I_3$, $CV$ is isometric. The hypothesis in the smaller dimension, followed by congruence with $C$, shows separability of
$$
 C^*(I-t C Q C^*)C=F-t F Q F .
$$
Its expectation is $I-tQ-(t/h)JQJ$. Averaging over the two choices of $J$ makes the subtracted correction $(t/h)(DQD^*+D^*QD)$. Both summands are positive product operators as $D$ is local of rank one. Adding this separable term proves the lifting step. Repeat on either side. For sufficiency in all smaller sizes, embed their witnesses locally by zeros into $5\otimes5$ as in the [main proof](proof.md).
