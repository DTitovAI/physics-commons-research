# Two qutrits with positive partial transpose increase classical capacity

Denis Titov · [PC-91663](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91663) · proposed full solution

**Theorem.** There is a PPT state $\rho$ on $\mathbb C^3\otimes\mathbb C^3$ and a fixed memoryless measure-and-prepare channel $\mathcal N$ with input dimension 27 and output dimension 3 such that, in bits per use,
$$
 C_\rho(\mathcal N)-C(\mathcal N)>3000\cdot 2^{-1000000}.
$$
The very small explicit bound serves only to witness strictness. No measurement outcome or other side message is transmitted separately.

[Wang, Theorem 3 and Appendix C](https://arxiv.org/abs/2612.34520) gives a $4\times6$ resource and asks about $3\times3$. I use the idea of a small coherent perturbation and an inverse marginal in the Schur complement. The changes are two **complex** amplitudes with an affine scalar envelope, a PPT state tailored to that envelope, and an input-dependent small diagonal mass paying exactly its scalar cost. A finite entropy estimate and a Weyl extension give the channel directly, without using the converse in Wang's Theorem 2.

## 1. Scalar cost

Use matrix units $E_{ij}=|i\rangle\langle j|$ numbered from 0 and set
$$
 A_1=E_{10}+E_{12},\qquad A_2=E_{20}-E_{11},\qquad G=E_{11}+E_{22}.
$$
For a qutrit state $\sigma$ write $a_j=\operatorname{Tr}(A_j\sigma)$ and $g=\operatorname{Tr}(G\sigma)$. Then
$$ |a_1|^2+|a_2|^2\le g\le1. \tag{1} $$
Indeed on a unit vector $(x,y,z)$ the left side is
$$
 |\bar y(x+z)|^2+|\bar z x-|y|^2|^2
 = (|y|^2+|z|^2)(|x|^2+|y|^2).
$$
The cross terms cancel even for complex phases. Convexity gives (1) on mixed states.

## 2. Resource

Use $[v]=|v\rangle\langle v|$ without normalizing $v$, and the order $AB$. Put
$$
 R=24[00]+[10+01+\tfrac14\,21]+[20+02]+\tfrac18([11]+[22]),
$$
where two digits in a ket expression denote a basis ket. Put $D=\operatorname{diag}(1,1/2,1/2)$, $T=(I\otimes D)R(I\otimes D)$ and $\rho=T/Z$ with $Z=26+37/64$. This specifies the shared state itself. No filtering step or postselection is required.

To check PPT, in the order $00,11,20,22$ the corresponding block of $R^{T_B}$ is
$$
\begin{pmatrix}
24&1&0&1\\
1&1/8&1/4&0\\
0&1/4&1&0\\
1&0&0&1/8
\end{pmatrix}.
$$
Eliminating $20$ leaves the $11$ diagonal $1/16$. Eliminating $11,22$ then leaves $24-16-8=0$. The other blocks are $[01+\tfrac14\,21]$, $[10]$, $[02]$ and zeros. The real diagonal congruence on $B$ preserves PPT.

Write $\beta=\rho_B$, $X_j=\operatorname{Tr}_A[(A_j\otimes I)\rho]$, $H=\operatorname{Tr}_A[(G\otimes I)\rho]$ and $g_*=\operatorname{Tr}H$. Direct contraction gives
$$
 Z\beta=\operatorname{diag}(26,19/64,9/32),\quad
 Zg_*=2+5/64,\quad
 ZX_1=\tfrac58 E_{10},\quad ZX_2=\tfrac12 E_{20}+\tfrac1{32}E_{11}-E_{00}.
$$
In particular $\beta>I/100$ and $0\le H\le\beta$. The decisive orientation of the inverse is on the **row** of $X_j$. Keeping only rows 1 and 2 respectively in column 0 gives
$$
 Q:=\sum_j\operatorname{Tr}(X_j^\dagger\beta^{-1}X_j)
 \ge \frac{25/19+8/9}{Z},\qquad
 Q-g_*\ge\frac{1385}{290871}=:\eta. \tag{2}
$$

## 3. A measure-and-prepare test

Let $t=2^{-1000000}$ and $L=\log_2(1/t)$. Define
$$
 \mathcal M(\sigma)=
 \begin{pmatrix}
 1-t(64+g)&\sqrt t\,a_1&\sqrt t\,a_2\\
 \sqrt t\,\bar a_1&t(32+g)&0\\
 \sqrt t\,\bar a_2&0&32t
 \end{pmatrix}. \tag{3}
$$
Here is an explicit physical implementation. For $j=1,2$ use both Hermitian parts $F=(A_j+A_j^\dagger)/2$ and $F=(A_j-A_j^\dagger)/(2i)$ with respective phases $c=1,i$. These are contractions by (1), applied to expectations on unit vectors. Use eight POVM elements $(I\pm F)/16$. For each outcome prepare a state on levels $0,j$ with diagonal $1-128t,128t$ and upper entry $\pm 8c\sqrt t$. Its determinant on these levels is $64t(1-256t)\ge0$. Complete the POVM with $(I-G)/2$ and $G/2$, preparing $[0]$ and $(1-2t)[0]+2t[1]$, respectively. The first eight effects sum to $I/2$ and their mean contributes $32t$ to each small diagonal, proving (3). In particular $\mathcal M$ breaks entanglement.

## 4. Finite entropy separation

All logarithms in entropies are base two. For any input $\sigma$, put $\delta=1-\lambda_{\max}(\mathcal M(\sigma))$. The first diagonal entry gives $\delta\le65t$. In the eigenvalue equation for the top eigenvalue the distance to either small diagonal is at least $1-130t$. Eliminating the last two coordinates and using (1) gives
$$
 \delta\ge t(64+g)-\frac{tg}{1-130t}\ge(64-260t)t.
$$
Since each of the two smaller eigenvalues is at most $65t$, we have the uniform bound
$$
 S_{\min}(\mathcal M)\ge(64-260t)t(L-7). \tag{4}
$$

Now apply (3) to half the shared state. With $X=[X_1\ X_2]$ the result is
$$
 \omega=
 \begin{pmatrix} C & \sqrt t X\\ \sqrt t X^\dagger &tB\end{pmatrix},\quad
 C=\beta-t(64\beta+H),\qquad B=\operatorname{diag}(32\beta+H,32\beta).
$$
Thus $(1-65t)\beta\le C\le\beta$, and the Schur complement divided by $t$ satisfies
$$
 P=B-X^\dagger C^{-1}X\ge0,\qquad
 \operatorname{Tr}P\le64+g_*-Q\le64-\eta. \tag{5}
$$
The channel's complex entries in (3) put $X$ in the top **row** of blocks. Swapping it with its entrywise adjoint would invalidate this use of (2).

For a positive matrix of any trace write $s(Y)=-\operatorname{Tr}Y\log_2Y$ with zero terms omitted. Factor $\omega=VV^\dagger$ using
$$
 V=\begin{pmatrix}C^{1/2}&0\\
 \sqrt t X^\dagger C^{-1/2}&\sqrt t P^{1/2}\end{pmatrix}.
$$
Pinching $V^\dagger V$ in its two blocks is an average of unitary conjugations. Since the two Gram matrices have the same spectrum,
$$
 S(\omega)\le s(K)+s(tP),\qquad
 K=C+t C^{-1/2}XX^\dagger C^{-1/2}.
$$
We have $\|K-\beta\|_1\le130t$ since the subtracted and added positive matrices each have trace at most $65t$, by $P\ge0$. In the diagonal basis of $\beta$, scalar concavity applied to each diagonal element of $K$ gives
$$
 s(K)\le s(\beta)+7\|K-\beta\|_1.
$$
Indeed diagonal pinching can only increase $s$, and the derivative of $-r\log_2 r$ at each eigenvalue of $\beta$ has magnitude below 7. Each summand of $s(P)$ is bounded above by $1/(e\ln 2)<1$, even if some eigenvalues exceed 1. Consequently
$$
 S(\omega)-S(\beta)\le(64-\eta)tL+916t. \tag{6}
$$
From (4) and (6) the entropy deficit is at least
$$
 t\,[\eta L-448-916-260t(L-7)]>3000t, \tag{7}
$$
using $260tL<1$.

## 5. Capacity with unrestricted block inputs

Use the input $\mathbb C^9\otimes\mathbb C^3$. The channel $\mathcal N$ measures the first register in its standard basis $k=(u,v)\in\mathbb Z_3^2$, applies $\mathcal M$ to the second register and conjugates the output by $U_k|j\rangle=\exp(2\pi i vj/3)|j+u\bmod 3\rangle$. Only that qutrit is output. This also breaks entanglement. Its minimum output entropy is that of $\mathcal M$ by concavity and the availability of a deterministic label.

For clarity, even if an unassisted input is entangled across uses, its output entropy is at least $n S_{\min}(\mathcal N)$. In a split into the first use and the rest, extend the output by the classical record of the first measure-and-prepare operation. Conditioned on the record the two output parts are product, and the second part is the output on a conditional input to the remaining uses. Strong subadditivity lower bounds the entropy of the rest given the first output by its entropy given the first output and the record. Induction gives the claim, in line with [Shor's additivity theorem](https://arxiv.org/abs/quant-ph/0201149). The Holevo bound and Fano's inequality give
$$ C(\mathcal N)\le\log_2 3-S_{\min}(\mathcal M). $$
In fact equality follows by twirling a minimizing input.

With assistance, use the uniform nine-letter ensemble. Alice appends the label $k$ to her share and sends the pair through $\mathcal N$. Bob's conditional states on the channel output and his retained qutrit are unitary conjugates of $\omega$. The Weyl average is $I/3\otimes\beta$ by summing phases and shifts. The [classical–quantum coding theorem for mixed states](https://arxiv.org/abs/quant-ph/9611023) achieves all rates below the Holevo information of this ensemble, using product encodings on independent copies and a joint decoder. Thus
$$ C_\rho(\mathcal N)\ge\log_2 3+S(\beta)-S(\omega). $$
Together with (7) this proves the theorem in the precise model of the question.
