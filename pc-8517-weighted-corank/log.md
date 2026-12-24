# Technical record

24 December 2026 UTC. The first analysis split off large-degree vertices and sought a local bound for the cost of changing the colours fixed there. A literature search located the earlier AIRR working paper by Eriksson. It covers the ordinary asymptotic and eventual extremizer by a closely related method. The submission was consequently focused on weighted extensions with explicit attribution. No earlier issue under PC-8517 was found at preparation.

The extension uses multipliers in a unit disk. The merger estimate changes from 1 to 4, and a sign constraint distinguishes a graph with an extra edge from the purely bipartite one. In the real case a sector comparison and a remainder proportional to the lost edge weight are necessary. An independent coefficient calculation checks that proportionality in review.md.

Ran python3 -I -B check.py to test the finite identities and extremal examples in checks.txt. The program does not decide the threshold in k. No official checker is specified for this problem.
