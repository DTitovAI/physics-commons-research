# Two exclusions at arbitrary loss

Denis Titov · Independent researcher · [Problem 72](https://openrsi.foundation/openrsi-physics/#task-frontier-knill-two-ancilla-cz)

Use [the reduction, equations (1)–(5) and the classification](proof.md). The following conditions concern only a few entries of the network. Neither assumes the total loss is small.

**Theorem.** Suppose an exact gate has $p\ge p_*=2/27$. Then (3) applies. Under **either** condition below its retained matrix is unitary, hence it is in (6) and $p=p_*$.

1. $D^\dagger D=xI$ with $0\le x\le1/3$. Thus every unit one-particle combination of the two helper inputs sends exactly the fraction $x$ of its intensity to the two designated detectors together. There is no assumption here on the bypass transmissions.
2. The two bypasses have unit-modulus transmissions and $|D_{11}D_{22}|+|D_{12}D_{21}|\le1/3$. In particular this covers $\|D\|_F^2\le2/3$ with perfect bypasses. There is no assumption here that $D$ has equal singular values.

### The first condition

By (5), the mixed case holds. By (3), $|d|\ge\sqrt{p_*}$. Under the first condition, rephase and permute helper and click coordinates so
$$
 D=\begin{pmatrix}a&b\\-b&a\end{pmatrix},\qquad
 a>b\ge0,\quad x=a^2+b^2,\quad d=a^2-b^2,\quad K=D/d .
$$
This follows by making one row real nonnegative and using orthogonality and the remaining phase. Contractivity in $[I,BK]G=[U,B(I+KD)]$ yields
$$
 I-UU^\dagger \succeq
 B\left((I+KD)(I+KD)^\dagger-KK^\dagger\right) B^\dagger
 =\frac{3d^2-x(1-x)}{d^2}BB^\dagger . \tag{12}
$$
Here $(I+KD)(I+KD)^\dagger=(3+x^2/d^2)I$. Write $t=|uv|$ and $r=\sqrt{2/3}$. Equation (3) and $d\le x\le1/3$ give
$1\ge t\ge\sqrt{p_*}/d\ge r$. In the original proof the trace comparison was reversed. In fact
$$
 \operatorname{tr}(I-UU^\dagger)-(1-t^2)=(1-|u|^2)(1-|v|^2)\ge0.
$$
Following [Zhang and Cui, review of this step](https://github.com/OpenRSI-Foundation/physics-commons/issues/1135), use $|u|^2+|v|^2\ge 2t$ to obtain
$$
 \operatorname{tr}(I-UU^\dagger)\le 2(1-t)
 =\frac{2(1-t^2)}{1+t}\le \frac{2(1-p_*/d^2)}{1+r}.
$$
First suppose $d^2>p_*$. Since $x(1-x)\le 2/9=3p_*$, the coefficient of $BB^\dagger$ in (12) is at least $3(1-p_*/d^2)>0$. Taking traces and cancelling the positive factor gives
$$
 \|B\|_F^2\le \frac{2}{3(1+r)}.
$$

From (4), multiplying by $B,B^t$ and taking entry $(1,2)$,
$$
 2|uv|\le |\operatorname{per}(BKN)|+
   |\operatorname{per}N|\,|\operatorname{per}B|/d
 \le\frac{\|B\|_F^2}{2}\left(\frac{x}{d^2}+\frac1d\right).
$$
Here $|\operatorname{per}T|\le\|T\|_F^2/2$ for any two-by-two matrix. Since $\|N\|_{\rm op}\le1$ and $KK^\dagger=(x/d^2)I$, we have $|\operatorname{per}N|\le1$ and $\|BKN\|_F^2\le (x/d^2)\|B\|_F^2$. As $x/d^2\le (1/3)/p_*=9/2$ and $1/d\le\sqrt{27/2}=(9/2)r$, we obtain
$$
 2r\le 2t\le\frac{9/2+\sqrt{27/2}}{3(1+r)}=\frac32<2r.
$$
The last strict comparison follows from $9/4<8/3$. This excludes $d^2>p_*$.

It remains to consider $d^2=p_*$. Now $t=1$, so $|u|=|v|=1$. The left side of (12) is zero. As $BB^\dagger$ is positive definite, $2/9-x(1-x)\le0$. But $2/9-x(1-x)=(1/3-x)(2/3-x)$ is nonnegative on the allowed interval and vanishes only at $x=1/3$. We show below that losses elsewhere are now impossible.

### The second condition

Rephase to $U=I$. The first inequality of (12) still holds with a general $D$. Since $B$ is invertible, it gives $KK^\dagger\succeq(I+KD)(I+KD)^\dagger$. A left null row shows $K$ is invertible. Thus $D+K^{-1}$ is a contraction. Write $m=D_{11}D_{22}$, $n=D_{12}D_{21}$, $h=|m|+|n|$ and $j=|m|-|n|$. From the explicit matrix in §2.1 and its squared Frobenius norm at most two,
$$
 h^3+3h j^2=4(|m|^3+|n|^3)\le|m-n|^2=h^2+j^2-|d|^2.
$$
The inequality uses $|D_{11}|^2+|D_{22}|^2\ge2|m|$ and its other-diagonal counterpart. Therefore, for $h\le1/3$,
$$
 |d|^2\le h^2-h^3+(1-3h)j^2\le 2h^2-4h^3\le 2/27 .
$$
The last function is strictly increasing up to $1/3$. Equality is forced, including equality in the trace bound. Thus $D+K^{-1}$ is unitary. The zero-entry and complex branches of §2.1 have $|d|\le1/4$, impossible here. On the remaining rotation branch $x=h=1/3$. This reduces to exactly the same block as before.

### Why the fixed helper block forces all remaining modes to be lossless

Let $D$ be the canonical block of (6), $U=I$, $l=1-x=2/3$, $O=lK-D^t$, and $B=\sqrt l\,V$. Then $O$ is real orthogonal and $V$ is an invertible contraction by the helper-column Gram. The two row combinations $[I,BK]$ have unchanged Gram under multiplication by $G$ by (12) with equality. Since $I-GG^\dagger\succeq0$ this implies
$$
 G\binom{I}{(I+KD)^\dagger B^\dagger}=\binom{I}{K^\dagger B^\dagger}.
$$
The lower block gives $N=(l K^\dagger-D)B^\dagger=\sqrt l\,O^t V^\dagger$. Put $X=O^t V^\dagger J\overline V O$. It is invertible and symmetric. Equation (4) now reads
$$
 {\cal A}(X)=(X^\dagger)^{-1},\qquad
 {\cal A}(Y)=\frac{l^2}{2}O^t\left(KYK^t-Y_{12}J/d\right)O . \tag{13}
$$
In fact $NJN^t=lX$, and $O^t V^{-1}J V^{-t} O=(X^\dagger)^{-1}$.

On $(I,Z,J)$, direct multiplication gives the matrix of $\mathcal A$ as
$$
 \begin{pmatrix}1&0&0\\0&7/9&\sqrt2/9\\0&4\sqrt2/9&5/9\end{pmatrix}.
$$
It has eigenvalues $1,1,1/3$. The distinction between eigenvalues and singular values is essential. Let $\tau(Y)=\operatorname{adj}(Y^\dagger)$, with the ordinary two-by-two adjugate. On these coordinates $\tau$ conjugates and changes the signs of the last two components. It commutes with $\mathcal A$ and squares to the identity. Applying $\mathcal A$ to (13) and using antilinearity gives
$$
 \mathcal A^2(X)=X/|\det X|^2 .
$$
Consequently $|\det X|\ge1$. But $|\det X|=|\det V|^2\le1$. Both singular values of $V$ must equal one. The two helper columns of $G$ thus have identity Gram. They are orthogonal to the other columns by positivity of $I-G^\dagger G$, giving $B^\dagger A=-D^\dagger N$. Since $N=\sqrt l\, O^t V^\dagger$ and $D^\dagger D=xI$, we get $A^\dagger A=xI$ and $N^\dagger N=l I$. Thus $G$ is unitary. The unit bypass rows leave no other entries in their columns, proving the theorem.

