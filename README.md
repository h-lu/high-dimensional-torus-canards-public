# When does a torus canard lie on an invariant torus?

[![Lean CI](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/workflows/lean.yml/badge.svg?branch=main)](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/workflows/lean.yml) [![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0-3b6ea5)](formalization/lean-toolchain) [![Palomar verified](https://img.shields.io/badge/Palomar-verified-brightgreen)](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-25-000117&version=1) [![Lean code license](https://img.shields.io/badge/Lean%20code-Apache--2.0-blue)](formalization/LICENSE)

**Haibo Lu** · Shanghai Institute of Technology · 24 December 2026

[Read the 49-page paper (PDF)](paper.pdf) · [Self-contained LaTeX source](paper.tex) · [Ten vector figures](figures/) · [Reproduction instructions](#reproducibility)

**Publication records:** [Hexagon 2612.07049v1](https://hexagonmath.org/2612.07049v1) · [Zenodo DOI 10.5281/zenodo.25591203](https://doi.org/10.5281/zenodo.25591203).

## Research question and background

A torus canard travels along fast periodic orbits through a fold, following both attracting and repelling branches. Local geometric singular perturbation theory explains how a passage can occur. But does a specified local passage belong to a genuine compact invariant torus after the trajectory leaves the fold neighborhood?

This paper develops that local-to-global question in the setting of high-dimensional fast–slow systems, building on work on generic torus canards such as [Vo (2017)](https://doi.org/10.1016/j.physd.2017.06.005).

## Main results

- **Theorem 1.1 — Local information does not determine global closure.** Two smooth systems with three fast and two slow variables agree near a fold of periodic orbits, with identical derivatives of every order in the small time-scale parameter at zero. Both have the same cylinder of local maximal canards and the two shrinking tori. In one family a further compact invariant torus contains the selected passages; in the other, no compact invariant set contains them.
- **Theorem 2.4 — Local crossing in arbitrary finite fast dimension.** With two slow variables, the paper gives a local crossing theorem for the stipulated fold and transverse conditions.
- **Theorem 3.2 — Sufficient conditions for global closure.** An invariant return graph and quantitative errors make it possible to test membership of a prescribed entrance point.
- **Theorems 5.1–6.2 and 7.3 — Control of the global return.** The paper analyzes exponentially small compensation and return losses, and constructs ambient systems realizing any chosen subset of two or three coexisting canard cylinders near integer resonance under the stated conditions.

The distinction is that a local crossing and a complete return are mathematically different requirements. Figure 5 illustrates the common local passage and the different exterior continuations; the proofs and precise hypotheses are given in the paper.

![Common local passage, distinct global returns (Figure 5)](figures/return-comparison.png)

For a quick reading, start with Theorem 1.1 and Figures 4–6 (pages 16–20). The ten vector illustrations connect the local fold, return graph, exponential scales and selective closure mechanisms to the proofs.

## Lean 4 formalization

The three principal theorems have complete Lean proofs with frozen statements: **Theorem 1.1** (local information cannot determine global containment), **Theorem 2.4** (the high-dimensional local passage theorem), and **Theorem 3.2** (global return and closure). The solutions pass local compilation, leanchecker, Con-Ron and Nanoda checks, and each theorem uses only the three standard Lean axioms. See the [formalization and verification overview](formalization/README.md), [source/statement correspondence](formalization/CORRESPONDENCE.md), and [verification evidence](formalization/records/VERIFICATION.md).

[Theorem 1.1 proof](formalization/Canard11/Solution.lean) · [Theorem 2.4 proof](formalization/Passage24/Solution.lean) · [Theorem 3.2 proof](formalization/Circuit32/Solution.lean)

Build all three targets from the repository:

```sh
cd formalization
lake exe cache get
python3 check.py
```

The CI badge reflects the GitHub Actions build and axiom audit. All three principal theorems have passed the official [protected-sandbox verification](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/runs/51706178031) and are registered together as [PALOMAR-2026-12-25-000117](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-25-000117&version=1) (high trust). The Lean code is Apache-2.0; the original signed manuscript is CC BY 4.0.

## Reproducibility

The signed A4 paper includes all ten figures, bibliography and numerical data. Both a self-contained source (`paper.tex`) and modular source (`paper/main.tex`) are included. The supplementary checks use exact arithmetic, symbolic identities and Arb interval arithmetic. Figure drawings are editable LaTeX/TikZ, not independent evidence for the theoretical results.

**Build the paper:** TeX Live with Latin Modern, AMS, mathtools, microtype, geometry, xcolor, TikZ and hyperref.

```sh
./build.sh
```

**Replay the supporting numerical and symbolic checks:**

```sh
python3 -m pip install -r requirements.txt
./reproduce.sh
sha256sum -c SHA256SUMS
```

The stored records supply exact expected outputs and plotting coordinates; the old calculation label “Figure 2” corresponds to Figure 6 of the current manuscript. Different toolchain versions may produce different PDF binary encodings.

## Citation

Haibo Lu. *When does a torus canard lie on an invariant torus?* 24 December 2026. Preprint, 49 pages.

The manuscript is licensed under CC BY 4.0. The supplementary source and computational materials are supplied for reproducibility; applicable third-party licenses remain unchanged.
