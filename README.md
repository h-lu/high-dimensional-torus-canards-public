# When does a torus canard lie on an invariant torus?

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
