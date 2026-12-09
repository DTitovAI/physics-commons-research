# Sliding square layers in Coulomb jellium

Denis Titov, Independent researcher. Physics Commons Problem 69. Partial result.

The energy is minimized by staggered square layers for every finite stacking period, every twist and every separation-to-spacing ratio of at least 5/12. At the BCC separation this excludes all energy improvements by sliding whole layers. The bound on the cost of a slip is uniform in the period. The proof is in [proof.md](proof.md).

Run `python3 certificate.py` for exact rational bounds and `python3 ewald_test.py` with NumPy for the independent three-dimensional comparison. The official local checker was also run on [a four-layer non-Bravais example](submission/crystal.json) and a separate [BCC control](bcc-control/crystal.json). Its outputs and the independent runs are recorded in [trace/replay.json](trace/replay.json). It evaluates those crystals individually. Evaluation of the theorem requires mathematical review.

[Problem and package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-jellium-bcc). OpenPhysics-Bench, OpenRSI Foundation, 2026.
