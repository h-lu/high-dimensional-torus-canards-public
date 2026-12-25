# Lean formalization of *When does a torus canard lie on an invariant torus?*

[![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0-3b6ea5)](lean-toolchain)
[![Lean CI](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/workflows/lean.yml/badge.svg?branch=main)](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/workflows/lean.yml)
[![License](https://img.shields.io/badge/Lean%20code-Apache--2.0-blue)](LICENSE)

This Lean 4 development formalizes the three principal theorems in the signed 49-page paper by Haibo Lu ([PDF](../paper.pdf)). The frozen statements preserve the paper's assumptions and conclusions. Each theorem has its own Challenge (specification), Statement (definitions for the proof), Solution (verified theorem), and comparator configuration.

| Paper theorem | Mathematical content | Frozen statement | Complete proof |
| --- | --- | --- | --- |
| 1.1 | Two five-dimensional systems share the local canard passage, all parameter jets and shrinking tori; only one admits compact global containment. | [Challenge](Canard11/Challenge.lean) | [Solution](Canard11/Solution.lean) |
| 2.4 | Strong local torus-canard passage at a simple fold in arbitrary finite fast dimension, including transverse crossing, estimates and an embedded suspension. | [Challenge](Passage24/Challenge.lean) | [Solution](Passage24/Solution.lean) |
| 3.2 | Sufficient conditions for a global return graph and its compact invariant torus; quantitative certificate for a prescribed entrance point. | [Challenge](Circuit32/Challenge.lean) | [Solution](Circuit32/Solution.lean) |

All three solutions compile locally without `sorry`, `admit` or extra axioms; each target depends on only `propext`, `Classical.choice`, and `Quot.sound`. There are 32 proof modules and 56,245 proof-module lines (excluding frozen definitions, proof entry files and the reused libraries). The complete development contains 93 Lean files and 100,733 lines, including the reusable library and specifications. See [verification evidence](records/VERIFICATION.md) for separate kernel checks and the important distinction between completed local verification and completed official Palomar verification.

## Reproduce

The toolchain and all Mathlib package revisions are pinned. From this directory:

```sh
lake exe cache get
python3 check.py
```

Or check one theorem: `python3 check.py Passage24` (other keys are `Canard11` and `Circuit32`). The GitHub Actions workflow builds each target, checks the frozen and released source hashes, and verifies the target's axioms. The dynamic CI badge reports the actual GitHub Actions result.

- [Paper correspondence (definitions, assumptions, conclusions)](CORRESPONDENCE.md)
- [Source provenance and license terms](SOURCES.md)
- [Frozen statement hashes](FROZEN-STATEMENTS.sha256)
- [Complete release source hashes](LEAN-SOURCES.sha256)

The comparator configuration for each theorem is `<target>/comparator.json`; challenge and solution are separate compilation units. The three targets have passed official [protected-sandbox verification](https://github.com/h-lu/high-dimensional-torus-canards-public/actions/runs/51706178031) and are registered together as [PALOMAR-2026-12-25-000117](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-25-000117&version=1). The audit used the unified challenge at [the registered source commit](https://github.com/h-lu/high-dimensional-torus-canards-public/tree/4a1844e11d1ed2ac11efb76cd4ba9b5264a6dd2e); the individual frozen statements and proofs are unchanged.

The Lean code is distributed under the [Apache License 2.0](LICENSE). The manuscript remains CC BY 4.0. Reused source and third-party code retain their existing notices and licenses.
