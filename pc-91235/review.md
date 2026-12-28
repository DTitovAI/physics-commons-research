# Internal audit of PC-91235

## What is claimed

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091235/) is a uniform worst-case existence question. The input is a smooth potential on Euclidean space accessed by exact point queries, with common side information. The four listed constraints include an all-observations OU Hessian bound. Both constructions in [proof.md](proof.md) use fixed accuracy 1/10. The quantified class permits additional local minima. No restriction on the computations between queries is used.

[Issue 12069](https://github.com/OpenRSI-Foundation/physics-commons/issues/12069) gives a prior negative answer. Its [theorem](https://github.com/polioyster-ux/PC-91235/blob/14c992891cab70afca6965f7312e865815f78d0f/Article.tex) permits arbitrary $k$, an important qualification beyond the example in its issue. The new regime in Section 7 is a simultaneous bound at $M=2d$, $d=\Theta(n16^k)$ and $L=O(n)$, with common exact normalization and minimum. In Sections 1–6 the separate tree method gives a larger moment budget. Padding the earlier theorem with independent standard Gaussians can already give large lower bounds in that latter regime.

## Tests of Section 7

* **Could the oracle learn the normalization?** The $c_i$ need not be equal and their product need not approach one. Normalizing before the threshold ensures unit Gaussian mean. The phase-dependent scalar $A$ occurs only in a flat-gated part. Oddness in the first coordinate then fixes the full partition function exactly. The half-space bias is independent of phases and of $A$.
* **Could the minimum move?** On the entire cylinder $|u|^2\le D/2$ the cutoff vanishes. Outside, the auxiliary part of the quadratic alone exceeds the largest possible log reward. The test is global.
* **Could an atypical OU observation select an auxiliary direction?** A bound by the full auxiliary trace has the wrong order. For an arbitrary direction the logarithmic Lipschitz constant of the penalty is $O(nk/\sqrt D)=O(\sqrt n)$. Applying the Gaussian shift identity at $\pm n^{-1/2}$ gives the required second moment independent of the conditional mean. A unit-variance auxiliary coordinate has conditional standard deviation at most one. The active coordinates use doubling around an arbitrary interval center.
* **Small-time and large-time scaling.** For a single Gaussian base variance $R^2$, direct differentiation of the conditional kernel gives $(\log H)''=(\operatorname{Var}(G)-1)/s^2$. The factor in the evolved log Hessian is $\beta^2/s^2=\alpha^2 R^2/(D_i v)$, at most $1/v$. The diagonal matrix version retains cross derivatives. For small $v$ the derivative bound is integrated directly, avoiding division by zero.
* **Adaptive queries and derivatives.** Even a high-order derivative is common to both inputs at cutoff equality by flatness. On a fixed random tape the path on the quadratic oracle is deterministic. The probability of a first discrepancy is bounded on that path, so no independence between the actual adaptive queries is assumed.
* **Scaling check.** For $k=\lfloor\log_{16}\log n\rfloor$, the total dimension is between absolute multiples of $n\log n$ and $L$ is proportional to $n$. Thus $\log(q_{\rm required})/L$ diverges even with $M=2d$. This statement uses the asymptotic sequence, with potentially large constants.

## Tests of Sections 1–6

For any word let $S_j$ be its sum of $\pm1$ increments to step $j$, $S_0=0$. The reflected score is $S_h-\min(-b,\min_{0\le j\le h}S_j)$. Hence scores starting at 0 and 1 differ precisely on $F_1$. Searching within a child can reveal answers in other parts of that child, so an argument treating all leaf guesses as independent would fail. The reference simulation in Section 2 stops at the half cap, counts repeated queries and compares each paid prefix. The charge through the first mark ignores later probes to that child. This is necessary for the recursive call.

For the Gaussian comparison, the ratio bound is $K^4$ after suffix averaging. Reducing it to $K^2$ fails at a last gate whose children are two score units apart. Exact bit transitions contribute no extra word probes at zero weights. The remote-mean test uses periodic wrapping, which holds for every mean.

[The tests](checks.txt) include finite adaptive strategies with all remaining subtrees enumerated, a reflected-walk check, the variance formula for a cosine tilt and Gaussian normalization via finite Fourier expansion. These finite examples are internal diagnostics. The unrestricted lower bounds are proved analytically.
