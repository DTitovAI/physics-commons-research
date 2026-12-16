# A quartet bound for the Wen layer with a soft three-dimensional displacement field

Denis Titov · Independent researcher

## 1. Statement and normalization

Here is an affirmative answer to the mathematical question on [PC-6842](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6842). The proof is variational. In particular, it will not require a gap above the fourth level of the coupled system.

Let $L$ be even, $N=L^2$, $\Lambda$ the periodic square layer, and $D$ the open box of side $3L$ in dimension three. The bath matrix is $h=t(6 I-\mathrm{Adj}_D)$ with $t>0$ fixed. Write $R:\mathbb R^N\to\mathbb R^{|D|}$ for inclusion on the central square, using the lower-left plaquette indexing of the question. For full position coordinates $x=a+a^\dagger$, set $u=R^T x$ and $G=R^T h^{-1}R$. Let $W_i$ be the alternating $ZYZY$ check starting at $i$, and $X_i$ the transverse Pauli at that site. A global change $x\mapsto-x$ and signed choices of $v_i$ let us write the model as
$$
 H=B(x)-J\sum_i W_i-\sum_i u_i(AW_i+v_iX_i),\qquad A>0,\quad J>0,
 \quad \|v\|_\infty\le\epsilon .                                    \tag{1}
$$
Thus $A$ in this notation is the magnitude of the original coupling, and all signs and zeros of the perturbations are allowed. The oscillator in Lebesgue representation is
$$
 B(x)=a^\dagger h a=-\nabla^T h\nabla+x^Thx/4-\operatorname{tr}(h)/2,
 \qquad a=\nabla+x/2 .
$$
All sums over $i$ are over the layer. At each fixed size $h>0$, the coordinate-linear perturbations are infinitesimally form bounded and the confining oscillator gives compact resolvent. We use its closed form domain, with smooth rapidly decreasing functions as a core.

**Theorem.** For each fixed $A,t,J$ as above there exists $\epsilon_0>0$ independent of $L$ and of the decay power, such that for every $n>0$ there is $C_n<\infty$ with
$$
 0\le E_4(H)-E_1(H)\le C_n L^{-n}
 \qquad (\|v\|_\infty\le\epsilon_0).                                \tag{2}
$$
Eigenvalues include multiplicities. Constants denoted by $c,C$ can depend on $A,t,J$ and fixed cutoff choices. Write $O(L^{-\infty})$ for bounds at every inverse power, uniformly in the indicated couplings. We work at sufficiently large $L$. Any bounded set of remaining sizes is absorbed in $C_n$ by form bounds and finite-dimensional trial spaces.

## 2. How the proof works

1. [Field localization](field.md) uses a rank-$N$ oscillator comparison only at the macroscopic scale. Except for a superpolynomial tail the layer field is near one of two aligned profiles in Euclidean norm on the whole layer. Individual sites can still be bad.
2. [Spin dressing](spin.md) is performed at one fixed profile in each well. A spin-only spectral flow gives a positive cost of order $L$ per plaquette defect up to terms relatively small in the defect count. The spin-only gap used here follows by a bootstrap. There is no spectral flow of the gapless bath.
3. [The centered form](center.md) chooses the two profiles using the mean spin force in the spin band. The spin rotation is independent of the actual oscillator variables. A sparse-set estimate for the Green matrix controls the bad fields without losing the zero-point energy of an entire layer.
4. [Distance cutoffs and replication](quartet.md) use the minimum Pauli weight of a syndrome, which can be large even for few defects. Applying a double commutator with smooth cutoffs in this distance bounds the large-distance tail to all orders. In the low-distance space local operators have identical matrix elements on all four logical labels. One low-energy vector then supplies a four-dimensional trial space.

These four arguments are parts of the proof of (2). In particular, closeness of a *classical* optimal profile or a perturbative delay at each fixed size alone would not give the claim.
