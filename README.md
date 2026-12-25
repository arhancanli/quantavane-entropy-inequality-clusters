# Where holographic entropy inequalities can fail: six kinds of regions around one causally connected group of surfaces

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In a static holographic state the entropy of a boundary region is the area of a minimal surface. These entropies obey strong subadditivity, monogamy of mutual information and many further linear inequalities, here called *static inequalities*. In a time-dependent configuration the entropy is the area of an extremal surface (Hubeny, Rangamani and Takayanagi, HRT). Strong subadditivity and monogamy still hold there, but some of the further inequalities fail in four and more bulk dimensions (two earlier preprints: [a violation](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation), [further ones](https://github.com/arhancanli/quantavane-hrt-inequality-map)). Where can such a failure sit?

## Result
Take the extremal surfaces on the larger side of an inequality. Put two of their connected components into the same **cluster** if they meet or if a causal curve in the bulk joins them, directly or through a chain of other components. A cluster divides the boundary into *kinds of regions*; the purifier is counted.

- **Theorem 3.** Under the assumptions below, for **every** static inequality the difference of the two sides is at least a sum of local differences, one for each cluster, between HRT entropies of ordinary boundary regions. A local difference is not negative if its cluster has at most five kinds of regions around it. So every violation needs a cluster with **at least six kinds of regions** around it.
- **Six is attained.** In the violation of our first preprint (four bulk dimensions, vacuum) there is one cluster, with exactly six kinds of regions. That it satisfies the assumptions below is itself an assumption, because the bulk is the vacuum.
- **Theorem 8, the cyclic five-party inequality.** It can fail only through a cluster that contains parts of **all five** surfaces and has at least six kinds of regions around it. The size of the regions, the displacement in time and the dimension do not matter. The proof consists of a few instances of strong subadditivity and monogamy, written out in the paper.
- **A warning.** For other inequalities a count of surfaces is not enough: there is an inequality with only three surfaces on the larger side that does not follow from subadditivity and monogamy.

Assumptions: every component of the surfaces separates the bulk slices through it; components without causal contact lie on a common slice; strong subadditivity and monogamy hold for the finitely many regions that occur, with one cutoff. Wall's theorems give the last point under the null energy condition and further conditions; in the vacuum it is an assumption.

## Why it is true
Two extremal surfaces without causal contact lie on one common slice and do not cross, so the static argument works between them. Trouble comes only from surfaces that are timelike to each other, and it stays inside a cluster. Around a cluster one sees an inequality of the same type for fewer regions. The cutting and gluing uses a *contraction map*. By a recent theorem of Grimaldi, Headrick, Hubeny and Shteyner every static inequality has one, with real values; after some terms are split into parts the values are 0 and 1. With four regions and a purifier, all static inequalities follow from strong subadditivity and monogamy. With five regions and a purifier they do not.

## What it does not say
- **The cyclic five-party inequality is not proved.** One case is left: a cluster with parts of all five surfaces and at least six kinds of regions. Five touching wedges of a disc with connected surfaces are of this kind, and nothing new is said about them.
- It does not say that six kinds of regions make a violation likely.
- One has to know which surfaces are in causal contact to use the theorems.
- Components that do not separate the bulk slices (some wormholes) are not covered. Neither are quantum corrections.
- Whether the inequality in the warning fails for HRT entropies is not known to us.

## What was known
- Strong subadditivity and monogamy for HRT entropies: A. C. Wall ([arXiv:1211.3494](https://arxiv.org/abs/1211.3494)). Monogamy for generalized entanglement wedges in arbitrary spacetimes, with a separate slice for each region: R. Bousso and S. Kaya ([arXiv:2404.11644](https://arxiv.org/abs/2404.11644)).
- The method of contraction maps, and the fact that four regions need only strong subadditivity and monogamy: N. Bao, S. Nezami, H. Ooguri, B. Stoica, J. Sully, M. Walter ([arXiv:1505.07839](https://arxiv.org/abs/1505.07839)).
- Not every static inequality has a contraction map with values 0 and 1, contrary to an earlier claim ([arXiv:2506.18086](https://arxiv.org/abs/2506.18086)), but every one has a contraction map with real values: G. Grimaldi, M. Headrick, V. E. Hubeny, P. Shteyner ([arXiv:2612.19239](https://arxiv.org/abs/2612.19239)). Theorem 3 uses this; the paper repeats their proof in short form.
- Computing with the connected components of HRT surfaces: V. E. Hubeny, M. Rangamani, M. Rota ([arXiv:1808.07871](https://arxiv.org/abs/1808.07871), [arXiv:1812.08133](https://arxiv.org/abs/1812.08133)). A reduction for groups of parties without correlation: V. E. Hubeny, M. Rota ([arXiv:2512.18702](https://arxiv.org/abs/2512.18702)).
- Three bulk dimensions: B. Czech and X. Dong for simply connected bulks ([arXiv:1905.03787](https://arxiv.org/abs/1905.03787)); B. Grado-White, G. Grimaldi, M. Headrick and V. E. Hubeny for wormholes with two boundaries ([arXiv:2407.07165](https://arxiv.org/abs/2407.07165)). The same authors give a sufficient condition in every dimension, by a graph ([arXiv:2502.09894](https://arxiv.org/abs/2502.09894)). Small perturbations of a moment of time symmetry: A. Mishra and A. Senthilkumar ([github.com/anshM123/MAJOR](https://github.com/anshM123/MAJOR)).
- We have not found the decomposition by causal contact, or the count of regions, in the literature. The paper says where we searched and where not. The statements are elementary, so they may be known.

Related repositories: [a static inequality that fails near a null plane](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation), [which inequalities fail in this way](https://github.com/arhancanli/quantavane-hrt-inequality-map), [the cyclic inequality with the symmetry of a polygon](https://github.com/arhancanli/quantavane-hrt-polygon-symmetry).

## Program
`programs/check_tables.py` checks the finite part in integers: the contraction map, the certificates for clusters that miss one of the five surfaces, the example in the warning, a contraction map with real values and its splitting, two identities, and the six vectors of the violation in our first preprint. It has controls that must be rejected. The output of a run is in `programs/output/check_tables.txt`. The geometric part of the proof is not covered by it.

    cd programs && ./run_and_check.sh python3 check_tables.py

## Status
Not peer reviewed, and nobody outside the project has checked it. Nothing has been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the program, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Program: MIT (`LICENSE-CODE`).
