# PC-91487 · Sharp planar velocity resolution via a square-root coupling of Fourier modes

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91487 · What is the sharp velocity resolution of a finite scattering aperture?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91487) · [Proposal #14409](https://github.com/OpenRSI-Foundation/physics-commons/issues/14409) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/ballistic-velocity-resolution/blob/d26c4e9703de482742f4cff5cb83eca619cd8ee6/proof.pdf)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Yes. With $L=\log(1/\epsilon)$ the limit of $(L/\log L)\Omega(\epsilon)$ is $2\pi$.

If two probabilities on the period-$2\pi$ two-torus agree at every Fourier mode $|k|_1<n$, their quadratic Wasserstein distance is at most $2\pi/n$. This includes atoms and arbitrary correlations. I construct one coupling for both coordinates from a common Fourier Gram matrix and the square root of an operator on its span. A trace inequality bounds the joint chord cost by a discrete Dirichlet energy. A diamond of frequencies and a finite cover give the geodesic constant without loss.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 with NumPy. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

Seven atomic examples test moment matching, both marginals, the diamond eigenvector, chord cost and projection. Three are lifts of the sharp example. Two have deficient Gram rank. These are consistency tests. The mathematical conclusion rests on the proof. The catalogue lists expert review and provides no automatic checker.
