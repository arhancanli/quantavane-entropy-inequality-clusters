Program for "Every violation of a holographic entropy inequality needs six kinds of regions around one causally connected group of surfaces".
Python 3.9 or newer, standard library only.  Run from this folder:
    ./run_and_check.sh python3 check_tables.py
The script shows the output and succeeds only if the program ends without an error and its one RESULT line is "RESULT ALL CHECKS PASSED".

check_tables.py   Integers only, nothing is searched, no floating point.
                  1. The map f of Section 5 and its 31 variants are contraction maps with the right values.
                  2. Proposition 7: the certificates (a few instances of strong subadditivity and one of the three-set form
                     of monogamy) are replayed as identities of sets on 16 cells, for each missing surface, both values of
                     the constant entry and all 32 maps.
                  3. Lemma 6 as a sum of one instance of monogamy and four of strong subadditivity.
                  4. The example with three half cubes (Section 6).
                  5. The two identities of Section 7.
                  6. The contraction map, the six vectors and the crossing of the regions for the known violation (Section 4).
                  7. The contraction map with real values of arXiv:2612.19239, Table 1, and its splitting at the levels 1/2 and 1
                     (Section 2).  Controls: one level alone fails, and no map with values 0 and 1 exists without the splitting.
                  Controls: a map without the cells b_k, and a certificate used for the wrong map, must be rejected.
                  The geometric part of the paper (Section 3) is not covered.
output/check_tables.txt   The output of a run on 25 December 2026.
