# Two ternary measurements against arbitrary finite alphabets

For [PC-863](https://openrsi.foundation/openrsi-physics/commons/p/PC-000863/), fix two ternary measurements at one site and allow arbitrary settings with arbitrary finite arities at least two at the other. We obtain 114 reduced classes after reducing only the variable side and separating event positivity. The proof gives the complete lifting rule, including mixed arities. The full problem over all scenarios remains open.

* [Proof and data format](proof.md) and [explicit integer representatives](atlas.json).
* [Internal review](review.md) and [technical work log](log.md).
* [Registered checker output](check_output.txt). Its Lean target is the different scenario (2,2,4,4). No Lean file is supplied or pass claimed. This submission requests mathematical review of the infinite-family part of the statement.

Run in this directory with Python 3.9 or later, standard library only, assertions enabled.

```sh
python3 -I -B check.py
python3 -I -B check.py 3 2 4 3
python3 -I -B trees.py
```

For a fresh generation with no atlas input, run `python3 -I -B generate.py` in a clean directory containing a copy of that script. Compare the output `atlas.json` byte for byte to the supplied file. The original runs are in [generation.txt](generation.txt), [checks.txt](checks.txt) and [trees.txt](trees.txt). The example with unequal arities 3,2,4,3 has 1,076 classes and 43,349,400 labelled facets. The lifting stage grows with the requested alphabet.

## Sources and scope

- [Werner's open question](https://oqp.iqoqi.oeaw.ac.at/all-the-bell-inequalities) and [Open Problems in Quantum Information Theory](https://arxiv.org/abs/quant-ph/0504166) give the wider problem.
- [Jesus and Zambrini Cruzeiro](https://arxiv.org/abs/2212.03212), §IV.D, give the 38-class test. Section IV.E and [Staufenbiel](https://arxiv.org/abs/2604.22859) provided the preliminary three-binary comparison.
- [Zambrini Cruzeiro and Gisin](https://arxiv.org/abs/2611.37893), especially §8.6, give the setting bound and the binary-opponent classification.
- [Yang and Qian](https://arxiv.org/abs/2612.25647), `2–4, give a related general theory of tight faces, circuits, reduction and counting. Their §3.5 treats three binary fixed settings. Their §7 takes a binary and a variable-arity measurement. We credit the overlapping principles. Our scope is the explicit saturation, including missing grid words, for the two-ternary fixed side against arbitrary alphabets.
- [Danilo Hernandez, #520](https://github.com/OpenRSI-Foundation/physics-commons/issues/520) and [companion account](https://raw.githubusercontent.com/unbowedgod/openrsi-physics-submissions/main/PC-863/README.md) address four outcomes at both parties. This submission has a different target.

The proposed contribution is the computed classification, with two exhaustive searches. No priority claim is made for general fixed-side reductions.
