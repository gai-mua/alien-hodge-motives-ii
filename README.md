<p align="center"><img src="assets/banner.png" alt="Alien Hodge Motives II"></p>

# Alien Hodge Motives II: Unitarity, Temperedness and the Hodge-Type Standard Conjecture

<p align="center"><b>Basic-locus cycles on Shimura varieties, and a fourfold over Q(ζ<sub>16</sub>)<sup>+</sup> whose reductions at 3 and 5 satisfy all the standard conjectures.</b></p>

<p align="center">
<a href="https://doi.org/"><img src="https://img.shields.io/badge/DOI--1E5A88?style=flat" alt="DOI"></a>
<a href="https://hexagonmath.org/2612.00359"><img src="https://img.shields.io/badge/Hexagon-2612.00359-1E5A88?style=flat" alt="Hexagon 2612.00359"></a>
<a href="LICENSE"><img src="https://img.shields.io/badge/paper-CC%20BY%204.0-0A131E?style=flat" alt="Paper: CC BY 4.0"></a>
<a href="LICENSE-APACHE"><img src="https://img.shields.io/badge/Lean%20code-Apache%202.0-0A131E?style=flat" alt="Lean code: Apache 2.0"></a>
<img src="https://img.shields.io/badge/Lean%204-71%20declarations%2C%203%20axioms-536372?style=flat" alt="Lean 4: 71 declarations, three standard axioms">
<img src="https://img.shields.io/badge/pages-232-536372?style=flat" alt="232 pages">
<img src="https://img.shields.io/badge/version-1.0.0-536372?style=flat" alt="Version 1.0.0">
<a href="https://orcid.org/0009-0000-8718-222X"><img src="https://img.shields.io/badge/ORCID-0009--0000--8718--222X-A6CE39?style=flat" alt="ORCID 0009-0000-8718-222X"></a>
<a href="https://github.com/gai-mua/alien-hodge-motives-ii/releases/tag/v1.0.0"><img src="https://img.shields.io/badge/release-v1.0.0-0A131E?style=flat" alt="Release v1.0.0"></a>
<a href="https://grothendiecklab.com/"><img src="https://img.shields.io/badge/GAI--MUA-research-1E5A88?style=flat" alt="GAI-MUA research"></a>
</p>

## What the paper proves

Grothendieck's Hodge-type standard conjecture asks for the positivity of the intersection form on algebraic classes. In
positive characteristic it is open beyond divisors. This paper studies the conjecture on the cycles that the basic locus
of a Shimura variety supplies in characteristic $p$, and turns positivity into a property of automorphic data.

For compact quaternionic Shimura varieties at an inert prime, and for the unitary Shimura varieties
$\mathrm{Sh}_{1,n-1}$, the intersection matrix of the basic-locus cycles on every generic automorphic part is a Gram
matrix: of twisted singlet vectors of a periodic spin chain in the quaternionic case, of Lagrange coefficient vectors
twisted by the duality involution of the Satake parameters in the unitary case. Positivity is therefore equivalent to
temperedness. In the unitary case the number of negative directions is exactly the number of pairs of Satake parameters
off the unit circle. With the Ramanujan conjecture, known in these cases, this proves the Hodge-type conjecture on these
parts in every dimension, on Tate classes that do not lift to characteristic zero, and on a family of non-abelian
Kuga–Sato motives.

For one explicit fourfold over the real cyclotomic field of conductor $16$, the Brandt module is computed and the
reductions at $3$ and $5$ are shown to satisfy the Tate conjecture and all the standard conjectures. The results are
organised into a theory, Alien Hodge Motives in three layers, in which the missing archimedean place of
characteristic $p$ is the unit circle of the Satake parameters. Within it the Hodge-type conjecture for a general
fourfold reduces to the existence of algebraic correspondences to uniformised motives, a statement weaker than the Tate
conjecture. The paper does not prove the standard conjectures for general fourfolds.

## The results at a glance

| Result | Statement |
|---|---|
| Theorem A | For quaternionic and unitary Shimura parts, the basic-locus intersection form is the Gram form of a periodic spin chain / Lagrange vectors; positivity ⇔ temperedness. |
| Theorem B | The fourfold over $\mathbb{Q}(\zeta_{16})^{+}$ satisfies the Tate conjecture and all standard conjectures at $3$ and $5$. |
| Theory | Alien Hodge Motives in three layers; the archimedean place is the unit circle of the Satake parameters. |
| Reduction | The Hodge-type conjecture for a general fourfold reduces to correspondences to uniformised motives, weaker than Tate. |
| Formal core | 71 declarations in Lean 4, no axioms beyond `propext`, `Classical.choice`, `Quot.sound`. |

## The architecture of the argument

The argument has three movements. First, the basic locus of a Shimura variety is described explicitly enough that its
cycles can be paired: the intersection numbers become entries of a Gram matrix whose vectors are read off from the
Satake parameters. Second, temperedness is identified with positivity of that matrix, through the spin chain in the
quaternionic case and the duality involution in the unitary case. Third, the local statements are assembled into a
theory of three layers, and tested on a fourfold where every object — Brandt module, cycle classes, intersection
matrix, reductions — can be computed exactly.

The reduction statement separates what is proved from what is conjectural: for a general fourfold, positivity would
follow from algebraic correspondences to uniformised motives, and that is strictly weaker than the Tate conjecture.
The paper is explicit about the boundary: general fourfolds are not proved.

## What is in this repository

| Path | Contents |
|---|---|
| `paper/` | the paper as published (232 pages) |
| `lean/` | the Lean 4 companion: 71 declarations, with `lakefile`, `lake-manifest`, `run_verify.sh` |
| `computations/` | the exact computations: Brandt module, intersection matrices, reductions, tables |
| `verification/` | the build, axiom and replay logs of the companion |
| `supplement/` | the anchor table: every Lean declaration the paper cites |
| `ledger/` | the metadata, references and statement hashes of the frozen version |
| `README.md`, `CITATION.cff`, `LICENSE`, `LICENSE-APACHE`, `NOTICE`, `SHA256SUMS` | citation, licences, digests |

The LaTeX source is not part of this repository; it is deposited with Hexagon, which compiles the paper.

## The Lean companion

The companion is a self-contained Lake project against Mathlib. It formalises the finite cores of the proofs: the
linear algebra of the spin chain, the Brandt-module arithmetic, the intersection matrices, and the reductions at 3
and 5. Every declaration is checked with only the three standard axioms.

```sh
cd lean
lake exe cache get
lake build
bash run_verify.sh          # builds, prints the axioms of every declaration, replays the kernel
```

`verification/` holds the logs of the frozen run: `build.log`, `axioms.log`, `replay.log`, `status.log`, and
`decls.jsonl`, the list of declarations with their axiom closures.

## Computations and verification

`computations/` contains the scripts and the outputs of every exact computation quoted in the paper: the Brandt
module of the fourfold over $\mathbb{Q}(\zeta_{16})^{+}$, the intersection matrices of the basic-locus cycles, the
reduction tables, and the checks of the numerical claims. The outputs are the frozen ones; the scripts recompute
them.

## Reproducing the paper

The paper's claims have three independent checks. The Lean companion decides the finite cores. The computations
recompute the arithmetic tables. The verification logs record the frozen build: `status.log` ends with `build exit 0`,
`axioms exit 0` and `replay exit 0`, and `axioms.log` lists the axiom closure of every declaration, with no axiom
outside `propext`, `Classical.choice` and `Quot.sound`.

## Relation to the other papers

This is the second of the Alien Hodge Motives papers of the GAI-MUA programme. The first constructs the motive and
proves the fixed-point theorem; this paper proves the Shimura-variety positivity and the fourfold; the third
abstracts the theory to Motivic Unification; the fourth proves the standard conjectures for cubic fourfolds and
Fano complete intersections in positive characteristic. Each paper is deposited and released on its own.

## Citation

```bibtex
@misc{ahm2,
  author       = {Vincent Liu},
  title        = {Alien Hodge Motives II: Unitarity, Temperedness and the Hodge-Type Standard Conjecture},
  version      = {1.0.0},
  year         = {2026},
  month        = dec,
  publisher    = {Zenodo},
  doi          = {},
  url          = {https://doi.org/}
}
```

## Licence

The text of the paper is licensed under the Creative Commons Attribution 4.0 International licence (`LICENSE`). The
Lean code and the scripts are licensed under the Apache License, Version 2.0 (`LICENSE-APACHE`). Mathlib is
distributed under Apache 2.0 by its authors and is not included here.

## Authorship and the use of AI

WiseMotif.ai is an AI-native company, and the work reported here was carried out throughout with AI assistance,
including the GAI-MUA engine itself. The architecture, the ideas and the theory of the engine originate with the
author, who is responsible for the work. The work is protected by copyright.
