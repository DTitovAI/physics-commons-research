# Reproduction and tests

Run both commands in the [README](README.md). The first is essential. It uses integer interval endpoints and throws an error on any depth-limited unresolved box. No external data file or numerical package is needed. The retained calculation splits level, second cosine, fourth cosine, cyclically. Both sine branches are considered and intervals overlap at split points. All 230501 terminal boxes close by depth 40.

The second script reconstructs Newton coefficients, checks rational inclusions on 1500 examples and checks inverse branches on 325 points. It independently builds Cartesian frames for 750 numerical tests of the azimuthal components and the four columns used in the minors. Only the first script and the analytic proof establish the exclusion.

As a sensitivity test the same interval primitives were run with 56 fractional bits, exchanging the order of the two cosine splits and expanding the last component as $2(1+t^2)u+4itv-2(1-t^2)h$. This gave 174572 leaves through depth 39. The variant source and output are in [the selected record](trace.jsonl) under `variant check`. This uses shared arithmetic and is an internal cross-check.
