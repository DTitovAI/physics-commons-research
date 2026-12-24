# YM-C6 · One spatial plaquette in four-dimensional SU(2)

[Theorem and complete proof index](proof.md) · [Analytical checks](audit.md) · [Problem](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C6/)

This is a partial result for the fixed-spacing Wilson model. At sufficiently large inverse coupling the upper estimate on the axial plaquette mass has order $\beta_W^{-1/7}$ in periodic limits and almost every full translation-ergodic component, with state-specific centering. The estimate on the spectrum concerns the spectral measure of the single plaquette. Its support need not be the entire physical spectrum.

## Comparison and attribution

* [Huai-Ming Yu, issue 4594](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594) and [the pinned proof](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C6/proof.md) are the primary antecedents. The prior result gives a one-step lower bound for every coupling in the periodic class, a sufficient condition $\beta_W\ge10^{120}n^{20}$ for an explicit positive window, an $O(\beta_W^{-1/20})$ mass upper bound, and the ordered correlation coefficient $3/(2\pi^4)$ and corresponding ordered window limit. Parts of that proof cover a wider class of states. We use its component argument, tree transport, quaternion curvature, integration by parts, cubical Hodge method, high differences, color pairing and axial Maxwell kernel. We do not claim priority for positive pairing, vanishing of the upper rate, or the coefficient.
* The present theorem obtains the coefficient for **jointly growing** lags $t=o(\beta_W^{1/7})$. The spectral limit works with any fixed scaled interval in that range. For $0<u<v$ the order of its weight follows for $\beta_W\ge B(u,v)n^7$ and large $n$. This improves an asymptotic sufficient power in the stated class. Yu provides numerical constants where our threshold is unspecified.
* [Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684) and [Titov, issue 6476](https://github.com/OpenRSI-Foundation/physics-commons/issues/6476) concern SU(3) spectral tests. The latter uses a Gaussian form after deleting factors at a reflection cut. Here translating one Gaussian feature yields an exponential moment estimate for strips. Odd reflection in a plaquette side and the local second derivative then allow the original SU(2) observable to be treated at both ends.
* [Chatterjee, Yang–Mills for probabilists, section 5](https://arxiv.org/pdf/1803.01950) gives a broader question about the length of plaquette correlations in four dimensions, including finite positive length at each coupling and divergence at weak coupling. Our result is axial, for a specific representation, set of limits and group. It gives a lower bound on the extended length, allowing infinity.
* A [related report, Hexagon 2612.05597v1](https://hexagonmath.org/pdf/2612.05597v1), naming Toru Tanaka as human sponsor and submitter, gives a weak-coupling upper rate of order $\beta^{-1/384}(\log\beta)^{35/32}$ for periodic axial real traces for a broader family of groups. We compare powers only, allowing fixed changes of coupling normalization. Its proof and formalization have not been audited here.
* For transfer background see [Lüscher's bibliographic record at DESY](https://bib-pubdb1.desy.de/record/396349). The specific positivity with deleted factors is justified in section 1. The [strong-coupling work of Shen, Zhu and Zhu](https://arxiv.org/abs/2204.12737) concerns a different regime. No weak-coupling gap is deduced from it.

## Reproduction

From this directory run the following with standard Python 3 and assertions enabled.

~~~sh
python3 -I -B rotations.py
python3 -I -B shell.py
python3 -I -B spectrum.py
~~~

Compare with [recorded outputs](check_output.txt). The randomized algebra checks use a fixed seed. Floating-point control counts near a tolerance can be platform dependent. The scripts use no network or simulation data. Their scope is detailed in the [audit](audit.md). There is no official program for the analytic proof or independent expert confirmation recorded here.

[Technical log](log.md) · [Three replay records](trace.jsonl) · [File digests](SHA256SUMS). Only selected technical records are provided. The original session export and full search and drafting history are absent.
