# Eight-Dimensional Convex Search Experiment

Experimental version for the 8-dimensional convex-space / integer-lattice
search prototype used in SU(2) Clifford+T candidate exploration.

The main script is:

```bash
python3 scripts/su2_lattice_search.py --angle 0.37 --epsilon 1e-7 --k-min 0 --k-max 20
```

For the conservative diagonal Rz subfamily:

```bash
python3 scripts/su2_lattice_search.py --angle 0.37 --epsilon 1e-7 --k-min 0 --k-max 20 --rz-unit-only
```

This is an experimental prototype. It uses exact `Z[sqrt(2)]` norm filtering
and floating-point target-distance checks for small-to-moderate denominator
exponents. It is not intended as a production fixed-dimension integer-point
enumerator.

Run the included tests from this directory with:

```bash
python3 -m unittest discover -s tests
```
