# Certified Supercritical Pitchfork Bifurcation and Full Three-Dimensional Morse Index Transition of the Heavy-Higgs Electroweak Sphaleron

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-28. (DOI: [10.5281/zenodo.25703962](https://doi.org/10.5281/zenodo.25703962))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25703962.svg)](https://doi.org/10.5281/zenodo.25703962)

We prove that in static three-dimensional SU(2)-Higgs theory at zero Weinberg mixing angle, across the heavy-Higgs mass-ratio interval `rho = m_H / m_W` in `[12.0, 12.1]`, the smooth Klinkhamer-Manton hedgehog sphaleron branch exists continuously across 1000 exact rational slabs inside certified 60-dimensional shooting boxes, maintains uniform full 3D nonradial stability outside `K = 0` even and exact 6-dimensional physical symmetry kernel, undergoes a unique strictly transverse Morse index transition `1 -> 2` at `rho_* in [12.03048, 12.03051]`, and spawns via a strictly supercritical `Z_2`-symmetric pitchfork (`E_{4,total} in [0.211468, 0.439028] > 0`) a local pair of lower-energy, physical Morse-index-1 bisphalerons for `rho > rho_*`.

## Main results

- **Continuous smooth sphaleron branch across `[12.0, 12.1]`.** Certified without gaps across `M = 1000` exact rational slabs linked by `999/999` 60-dimensional Krawczyk endpoint continuations (deterministic slab-indexed seeds with `19/19` shard seams audited across all 60 coordinates = `1140/1140` mutual uniqueness-box inclusions in `results/seam_60d_audit.txt`; uniform contraction norm `<= 0.337381 < 1`), with `-1 < w(r) < 1` and `0 < h(r) < 1` globally on `(0, infinity)`.
- **Uniform 3D nonradial stability and exact 6D symmetry kernel.** Uniform tail constant `c_1(rho) <= 3.63412 < 3.70 < 4.452 < 57/4 - 4*sqrt(6)` certifies strict positivity of all `K >= 5`; Hardy-shifted `LDL^T` (`r^2 V + (1/4) I > 0` on `(0, 12]`, min pivot `>= 0.590476`) paired with tail positivity on `[12, infinity)` certifies all six blocks `K in {2, 3, 4}`; `K = 0` odd (`H_+`) satisfies `H_+ >= 0.90 m_W^2 I`; and `K = 1` carries the exact 6-dimensional translation + custodial symmetry kernel with spectral gap `>= 0.50 m_W^2` (total physical kernel dimension `6` away from `rho_*` and `7` at `rho_*`).
- **Unique transverse crossing and Morse index transition `1 -> 2`.** The isolated simple second eigenvalue `mu_1(rho)` of `K = 0` even crosses zero uniquely at `rho_* in [1203048/100000, 1203051/100000] = [12.03048, 12.03051]`, with certified Hellmann-Feynman slope `d(mu_1/m_W^2)/drho <= -0.203155` across `[12.0297, 12.0313]` and in `[-0.375762, -0.260958]` on the crossing window (physical Morse index `1` on `[12.0, rho_*]` and `2` on `(rho_*, 12.1]`).
- **Supercritical pitchfork and local index-1 bisphaleron creation.** A `Z_2`-equivariant Lyapunov-Schmidt reduction with a Lean-proved coercive Hilbert-space residual sandwich certifies `E_{4,direct} in [0.883392, 0.936832]`, `E_{4,corr} in [-0.671927, -0.497801]`, and `E_{4,total} in [0.211468, 0.439028] > 0`, proving supercritical creation of a local `Z_2`-conjugate pair of lower-energy, physical Morse-index-1 bisphalerons for `rho > rho_*`.

Nonzero Weinberg mixing angle, higher-`rho` bifurcations beyond `12.1`, global uniqueness of the sphaleron branch, and global continuation of the bisphaleron branch lie outside the scope of this work.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `electroweak-sphaleron-heavy-higgs-pitchfork.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | a plain-language introduction for non-specialists |
| `code/` | standalone zero-`libm` strict-C99 MXCSR interval certifier, exact SymPy block and bisphaleron verifier, and 28-digit Arb cross-check |
| `lean/` | standalone Lean 4.36.0 algebraic kernel (`Algebra`, `TailBound`, `GhostSplit`, `Bifurcation`, `Pitchfork`) |
| `figures/` | three Okabe-Ito publication figures (PDF and PNG) and `make_figures.py` |
| `results/` | archived `%a` certificates, 3-way `-O0`/`-O2`/`UBSan` parity, disassembly, sabotage, SymPy, Arb, Lean logs, and `SHA256SUMS` |
| `PROVENANCE.md` | commit log, authorship, and unformalized-prose lemma inventory |

## Verification

```text
make c99 ubsan parity   # fast 3-way -O0/-O2/UBSan parity (points, sabotage, [300,311))
make slabs              # full single-process continuous 1000-slab C99 sweep (-O2)
make parity-full        # full continuous 1000-slab 3-way -O0 == -O2 == UBSan parity
make seam-audit         # deterministic 19-seam (1140-coordinate) 60D seam comparator
make selftest           # unsabotaged control + 10/10 sabotage rejections
make python             # exact SymPy proof + 28-digit Arb check (to build_python/)
make lean               # Lean 4.36.0 build, leanchecker, and 68/68 #print axioms audit
make figures            # regenerate PDF and PNG Okabe-Ito figures
make verify-sums        # verify SHA-256 checksums in results/SHA256SUMS
```

## Cite as

Michaël Perreault, *Certified Supercritical Pitchfork Bifurcation and Full Three-Dimensional Morse Index Transition of the Heavy-Higgs Electroweak Sphaleron*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The manuscripts, archived certificates, and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The C99 code, Python scripts, and Lean 4 formalization are licensed under the MIT License (`LICENSE`).
