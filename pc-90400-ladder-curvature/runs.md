# Ladder probabilities and their analytic boundary correction

The run decomposition, largest-priority recurrence, generating functions and the observation of cancellation at the first pole come from §§4, 9, 11–12 of [Zhang and Cui's proposal note](https://github.com/DelicateNorman/ladder-jamming-curvature/blob/50c1d54a8bff85803b63ee41d316a07d04c00622/proof.md). Here are the derivation and the quantitative continuation used in this solution.

## Runs

Give sites independent uniform priorities, larger first. Both ends of a maximal pattern are occupied, holes are isolated, and particle rows alternate when holes are skipped. Indeed the two sites in an empty column need opposite-row blockers on its two sides. These conditions also suffice. There are two choices of starting row. Removing the first particle of each of the $h+1$ runs leaves a weak composition of $t=n-2h-1$.

A prescribed pattern occurs exactly if every outside site has a higher-priority neighbor in it, by induction in processing order. Condition on the particle priorities. Outside tests are then independent. In a nonempty column the test has probability equal to the maximum of the priorities in that column and its adjacent nonempty columns. In a hole the two tests give the product of the flanking priorities. Thus runs have separate weights
$$
 W_j^{ab}=\int_{[0,1]^j} x_1^a x_j^b
 \prod_{i=1}^j\max(x_{i-1},x_i,x_{i+1})\,dx,\qquad x_0=x_{j+1}=0.
$$
The flags $a,b$ indicate flanking holes. Set
$$
 C=\sum_{j\ge1} W_j^{00}z^j,\quad E=\sum_{j\ge1} W_j^{01}z^{j-1},
 \quad S=\sum_{j\ge1} W_j^{11}z^{j-1}.
$$
By reflection the two end runs use the same series. Hence
$$
 p_{n,0}/2=[z^{n-1}]C/z,\qquad p_{n,h}/2=[z^t]E^2 S^{h-1}\quad(h\ge1).
$$

## Recurrence

Let $W(j,a,b,l,q)$ allow deletion of the first or last maximum when $l=0$ or $q=0$. A singleton retains its maximum only for $lq=1$. Empty intervals have weight one. View each power or retained maximum as the probability of a separate outsider comparison. Of the $d=j+a+b+(j-2+l+q)$ priorities for $j\ge2$ (use $d=1+a+b+lq$ for a singleton), the largest must belong to a particle. Conditioning on its location satisfies all incident comparisons, and the remaining two sets of relative orders are independent. Therefore
$$
 dW(j,a,b,l,q)=\sum_{i=0}^{j-1}W(i,a,0,l,0)W(j-1-i,0,b,0,q).
$$
Use ordinary series $V,T,Y$ starting at degree zero for the flags $(a,b,l,q)$ respectively $(0,0,0,0),(1,0,1,0),(0,0,1,0)$. Multiplication of the recurrence by $z^j$ and summation, including the singleton of $V$, gives, with $B=z^2S,\ U=zE$,
$$
 2zV'-2V=zV^2-2-z,\quad 2T'=TV,\quad 2zY'-Y=zYV-1,
$$
$$
 B'=zT^2/2,\qquad U'+U/(2z)=TY/2,\qquad C'=Y^2/2 .
$$
For $D=(1-z)e^z$, direct substitution and the initial coefficients ($V(0)=V'(0)=T(0)=Y(0)=1$, $B(0)=0$) give
$$
 V=1+2ze^z/(1+D),\quad T=2e^{z/2}/(1+D),\quad B=(1-D)/(1+D).
$$

## Removing both end singularities

Let $H=1/S$, $J=Y/T$ and $A=e^{-z/2}-(1-z)e^{z/2}$. Then
$$
 2zJ'-J=-[e^{-z/2}+(1-z)e^{z/2}]/2 .
$$
Writing $I=J/\sqrt z$ gives $I'=-1/(2z^{3/2}T)$, $(\sqrt z\,U)'=B'I$ and $C'=B'I^2$. Integrate the derivatives of $\sqrt z\,U-BI$ and $C-BI^2$ from zero. With
$$
 G=z^{-3/2}\int_0^z A(v)/(4v^{3/2})\,dv
$$
the results are
$$
 EH=J+HG,\qquad
 R_0=C/z-E^2H=\frac1{2z}\int_0^z J(v)A(v)/v^2\,dv-2JG-HG^2 .
$$
The square roots can first be taken on the positive real line. All final expressions have ordinary power series, since $A$ starts at degree two. The coefficients of $J,G$ at degree $i$ are respectively
$$
 \frac{-((-1)^i+1-2i)}{2^{i+1}i!(2i-1)},\qquad
 \frac{(-1)^i-1+2(i+2)}{2^i\,8(i+2)!(2i+3)} .
$$

Take $r=1+W_0(e^{-1})$ where $W_0$ denotes the positive Lambert branch, so $D(r)=-1$ and $1.278<r<1.279$. For $z=ry$ define
$$
 P(z)=2\int_0^1 v e^{zv}\,dv,\qquad
 F(y)=H(z)/4=1/P(z)-z^2/4,\quad k(y)=F(y)/(1-y)-1,\quad a(y)=(J+HG)^2(z).
$$
Indeed $1-D=z^2 P/2$. Thus $F(0)=1,\ F(1)=0,\ k(0)=0$.

For $|y|\le2$ we have $|z|\le2.56$. Rotating the integral for $P$ by $-\operatorname{Im}(z)/2$ gives $|P|\ge e^{-2.56}\cos(1.28)>0.02$. Hence $|F|<60$, and $|k|<64$ by the boundary estimate on $|y|=2$ and removability at one. The series above give $|J|,|G|<10$ (bound the coefficients by $2/(2^i i!)$). Likewise $|A/z^2|<10$ by the series for $A$, whose coefficients at degree $i+2$ are $((-1)^i-1+2(i+2))/(2^{i+2}(i+2)!)$. The integral along the straight segment now gives
$$
 \sup_{|y|\le2}\max(|a(y)|,|R_0(ry)|)<10^8 .
$$
These loose bounds include the origin and are used only for tails and the zero-hole correction.

## Small lengths

The finite calculation in [finite.py](finite.py) works directly in $z$. It uses $Y=TJ$, $C=\int Y^2/2$, $[z^i]E=[z^i]\,(TY)/(2i+3)$ and the product $E^2 S^{h-1}$ advanced by one multiplication per layer. For the first layer $h=0$ it uses $C$ without approximation. Every needed coefficient is within the stored truncation. With $N=t+h$ the static factor is
$$
 \frac{d_{n,h-1}d_{n,h+1}}{d_{n,h}^2}
 =\frac{h(N+1)t(t-1)}{(h+1)N(t+1)(t+2)}.
$$
The program cross-multiplies this rational factor against the kinetic ratio of the three half-probabilities. The strict tests use enclosing Arb balls at 128 bits. Any undecided inequality fails. The equality case uses exact rational arithmetic and an independent recursion on the graph. For each possible first vertex of the remaining induced graph delete its closed neighborhood, increment the particle count by one and average with equal weights. This is valid by uniformity of the residual order. At $n=5$ the three layer sizes are $2,6,2$.
