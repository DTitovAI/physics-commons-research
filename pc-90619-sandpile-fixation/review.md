# Internal review of PC-90619

This is an internal attempt to falsify the argument. Independent expert review is pending.

## Question and scope

[Yue Ma's proposal, issue 4989](https://github.com/OpenRSI-Foundation/physics-commons/issues/4989) asks for the inequality $\mu_c\ge 0.6$ for iid Poisson initial data on the line and rate-one pair topplings with two independent symmetric jumps. Section 1 of the proof gives the stack-to-time implication, Section 2 controls the mean loss and Section 3 proves survival for each fixed $\mu<29/36$. No assertion at $\mu=\mu_c$ is required. Since $29/36-4/5=1/180$, the second milestone follows, with a small margin. The third milestone at $0.9$ does not follow. No question about the numerical estimate or about an upper bound is settled here.

## Tests of the argument

* **The two histories share a stack.** Treating their misses as independent would predict $1/16$ in the large-level limit at gap two. In fact the first overshoot leaves exactly one level to try, giving $1/12$. The proof uses the latter bound. For an independent derivation of the single miss law, the renewal hitting probabilities have generating function $1/(1-2z/3-z^2/3)=(3/4)/(1-z)+(1/4)/(1+z/3)$. Subtracting the coefficients from one gives the stated formula, including the compulsory hit at zero.
* **Availability of a second choice.** With gap two the probability of a hit at distance two and increased right total, starting at the lower hit and ignoring repeats, is exactly $(2/3)^2$. Two consecutive mixed pairs are required. An all-left pair hits the upper level with unchanged right total. Counting it as a split would overstate persistence. Counting repeats only on the complementary event keeps their independence from the positive increments intact.
* **Another drift check.** At zero error the lower transitions to the double state are $1/4$ and $1/2$. The comparison chain spends $1/3$ of the time there, giving $(2/3)(1/4)+(1/3)(1/12)=7/36$. The proof uses a conditional potential rather than assuming stationarity or a Markov law for the actual histories. Dropping the potential would leave a worst-state cost of $1/4$.
* **Exceptional loads.** At flux $f$ a target below $K$ implies $f+\eta>1-K$ because $R\ge0$. The virtual failure step must exit the safe region, so an infinite live path cannot contain such a step. Poisson tails give a uniform exponential remainder before stopping. Empty sites in the buffer need only positive probability for fixed $M$.
* **Global histories.** Each count belongs to a real finite prefix of its own stack. A completed site remains balanced under all extensions of that history. A branch of the retained tree satisfies all sites at once. In a killed restriction, deleting outside input can only make the first violation harder.
* **Finite tests.** [Code](check.py) and [output](checks.txt). The program enumerates the ordered positive increments through level 16 using integer weights and checks 64 target pairs. It also checks the flux identity, parity and all retained balances on 40 finite ray trials with a deterministic empty buffer. The finite trials do not estimate $\mu_c$.

## Literature and priority

[Podder–Rolla](https://arxiv.org/abs/2001.04268) establish the lower bound $1/2$ with a more general jump bias. [Hoffman–Hu–Richey–Rizzolo](https://arxiv.org/abs/2212.08293) and [Campailla–Forien–Taggi](https://arxiv.org/abs/2410.18905) address upper bounds. The spatial optimization viewpoint has precedents in [activated random walk](https://arxiv.org/abs/2406.01731). The nearby [uniform toppling rule](https://arxiv.org/abs/2603.16304) gives a different law for a pair. The present probabilities rely on the weights $1/4,1/2,1/4$. The accompanying study of PC-90608 also uses flux profiles. Its cutoff theorem is not needed here.

A search for fixation and critical density of the one-dimensional stochastic sandpile and a comparison of public intake texts and listed contributions found no earlier proof of this bound under the same assumptions. This is a search result without a guarantee of priority.
