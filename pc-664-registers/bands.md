# An exponential resolution test in the same model

This companion to [the main proof](proof.md) uses precisely its Hamiltonian (2) and its four charges. It quantifies why the word **eigenvector** matters. The energy centres below are allowed to track a band. All widths here are in total energy.

Fix $e\in(0,1)$, $n=L-3$, $w$ nearest $ne$, and $c_w=w+1/2$. Choose either of the following centres, and write $\nu$ for the order of contact of the dispersion with that energy at the selected angle.

| Centre $E_*$ | Angle $\phi$ | $\nu$ |
|---|---|---|
| $c_w$ | $\pi/2$ | 1 |
| $c_w+1/128$ | $0$ | 2 |

For $0<a<\nu\log 2$, let $J_L=[E_*-\exp(-aL),E_*+\exp(-aL)]$. For every momentum and every $\eta>0$, for all sufficiently large $L$, there is a subspace of its joint charge and $J_L$ subspace of dimension at least
$$
\exp\{[s_*(e)-a/\nu-\eta]L\}.
$$
Every unit vector in this subspace exceeds the microcanonical reading of the same fixed local projection by a fixed positive amount. The projection and amount can depend on $e,\eta$, and are uniform in momentum and $L$. The whole $J_L$ rank in each momentum has exponential rate $s_*(e)-a/\nu$. Thus the exponent can be approached as closely as desired, allowing the observable and gap to change. The constructed subspace is not claimed to be invariant.

**Rank upper bound and reference.** By Section 4 the allowed angles in each momentum form a shifted grid of $K_{n,w}$ points with equal spacing. Inverting the cosine near the indicated energy gives one or two arcs of total length comparable to $\exp(-aL/\nu)$, uniformly in the grid offset. No other weight occurs. Formula (4) gives the stated full-band exponent after multiplying by the arc fraction, with an additive grid counting error $O(1)$. This also gives a lower bound since the exponent is positive. Section 6 gives the same local reference limit for this moving energy window, separately or with momenta pooled, as $w/n\to e$.

**Biased intervals in the cycle.** Choose a small $\alpha\in(0,e)$ and $b=\lfloor\alpha n\rfloor$. There are $\binom{n-b}{w-b}$ words $x$ whose first $b$ bits are ones. By continuity of binary entropy $h(p)=-p\log p-(1-p)\log(1-p)$, we can and do take $\alpha$ small enough that
$$
(1-\alpha)h\!\left(\frac{e-\alpha}{1-\alpha}\right)>h(e)-\eta/2 .
$$
For each such $x$, use the arc from the entry at $y=0$ up to but excluding the entry at $y=2^n-1$. Its length is at least $2(n+1)(2^n-1)$. Throughout, the prefix retains its outer ones, represented by data or P letters, and at most one head interrupts it. Let $A$ project onto a run of $r$ consecutive letters counted by $N$, where $r$ is fixed so large that $e^r<\alpha/4$. In every word of every selected arc the average over translates of $A$ is at least $(b-2r)/L$ by counting subintervals. This diagonal inequality holds for arbitrary superpositions supported there and on all their translates. In a momentum eigenstate the average is the single-site-placement reading. Its limiting thermal reference is $e^r$.

**Wave packets.** Set $B=\lceil L\exp(aL/\nu)\rceil$. Place packets of length $B+1$ with at least four unused sites between them and at the ends of each selected arc in one tour. Here sites of a packet are consecutive vertices of the cycle of configurations. For each $x$ this gives at least $c\,n2^n/B$ packets with $c>0$ for large $L$. On the packet and its two neighbouring vertices gauge away the forward phases by multiplying basis vectors by their cumulative phases. In this basis the Hamiltonian minus $c_w$ is the two-way unit shift divided by 256. Use coefficients proportional to
$$
e^{ij\phi} f(j/B),\qquad f(t)=t^2(1-t)^2\ \ (0\le t\le1),\qquad f(t)=0\ \text{otherwise}.
$$
The squared norm before normalization is comparable to $B$. At $\pi/2$ the residual uses first differences bounded by $C/B$. At zero it uses centred second differences bounded by $C/B^2$ since the derivative of the extended function is Lipschitz. These estimates include both ends. After normalization the residual norm at $E_*$ is at most $C B^{-\nu}$.

Project each packet to a chosen momentum by summing its $L$ translates with the appropriate phases and factor $L^{-1/2}$. All those supports, enlarged by one vertex for the residual, are disjoint: they lie within separate packet slots with distinct delimiter placements or disjoint positions in the same tour. The resulting vectors are orthonormal and the residual estimate holds on their entire span. The dimension is at least $\binom{n-b}{w-b}c\, n2^n/B$, as required at the exponential scale.

Finally project this span spectrally to $J_L$. By the spectral theorem the omitted norm on unit vectors is at most $C B^{-\nu}\exp(aL)=O(L^{-\nu})$. This map is injective and preserves momentum. Every normalized image differs by $o(1)$ from a normalized preimage, so still has, for instance, a gap at least $\alpha/3$ above its reference for large $L$. This completes the proof.

The distinction between narrow bands and exact eigenvectors is also central to [contribution 1873](https://github.com/bochencs/pc0664-eth-narrow-band-obstruction/blob/2003de61885776a1edc63f0288bfd22a8cf95e8d/PROOF.md). That work has broad Hamiltonian coverage. Here a specific Hamiltonian allows exponential resolution within the same four-charge sector in which every exact eigenstate obeys the diagonal bound.

