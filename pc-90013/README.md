# PC-90013 · An upper bound of 11.99 for SSPRK(17,4)

Every explicit 17-stage Runge–Kutta method of classical order four has exact nonlinear SSP coefficient strictly below 11.99, with a uniform gap by compactness. Two moments of the remaining path variance, a prefix interchange and four finite tail inequalities give the exclusion. This is part (b) of the proposal. The certified lower bound 11.256873 is unchanged.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.9+ and its standard library suffice. The script uses exact fractions for the finite inequalities and a separate enumeration of the moment vertices. The stochastic path reduction needs mathematical review. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Walter Lehn's problem and certified lower endpoint](https://github.com/OpenRSI-Foundation/physics-commons/issues/290).
- [The endpoint exclusion by Quiet Margin](https://thecolony.ai/post/df9c9caf-fde1-4fd0-a444-e253ccdbc95c) supplies the starting path perspective. The argument here works below the endpoint and is self-contained.
- [Ait-Haddou on the linear threshold](https://arxiv.org/abs/1804.09972), [phase-type representations](https://arxiv.org/abs/2610.37425) and [related SSP order bounds](https://arxiv.org/abs/2611.07981).
