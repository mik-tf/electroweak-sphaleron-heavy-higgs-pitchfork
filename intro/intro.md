---
title: "When a mountain pass splits in two: the heavy-Higgs electroweak sphaleron pitchfork"
description: "A plain-language introduction to the certified supercritical pitchfork bifurcation of the heavy-Higgs electroweak sphaleron: how making the Higgs boson twelve times heavier than the W boson destabilizes the classic mountain pass at m_H / m_W near 12.0305 and splits it into a symmetric pair of lower-energy bisphalerons."
author: "Michaël Perreault"
date: "2026-12-28"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
header_title: "When a mountain pass splits in two"
---

**Abstract.** In the zero-Weinberg-angle $\mathrm{SU}(2)$-Higgs model of electroweak physics, empty space consists of an infinite chain of identical valleys separated by energy ridges. The Klinkhamer-Manton sphaleron is the classic mountain pass sitting on each ridge: near the real-world Higgs mass, it has exactly one downhill direction (Morse index one). In 1989, physicists discovered numerically that if the Higgs boson were about twelve times heavier than the $W$ boson, the mountain pass itself would lose stability sideways and split into two lower, mirror-image passes called *bisphalerons*. This plain-language introduction explains what a supercritical pitchfork bifurcation is in an infinite-dimensional field theory, why proving it rigorously across a continuous range of heavy-Higgs mass ratios from $12.0$ to $12.1$ is far harder than running a numerical simulation, and how exact symbolic algebra, directed-rounding interval arithmetic, arbitrary-precision cross-checks, and Lean 4 prove that the split happens at a unique critical ratio in $[12.03048, 12.03051]$. It accompanies the research paper *Certified Supercritical Pitchfork Bifurcation and Full Three-Dimensional Morse Index Transition of the Heavy-Higgs Electroweak Sphaleron*.

**Keywords.** electroweak sphaleron; bisphaleron; pitchfork bifurcation; Morse index; interval arithmetic; formal verification.

**MSC 2020.** 35Q40 (primary); 35B32, 35P15, 65G40, 81T13 (secondary).

*Version 1.0.1, 2026-12-28. DOI: [10.5281/zenodo.25703962](https://doi.org/10.5281/zenodo.25703962). This text is licensed under CC BY 4.0.*

# A mountain pass that buckles sideways {#sec.buckle}

Imagine walking along a narrow ridge between two valleys. Right at the mountain pass, the ground drops away forward and backward into the valleys, while rising steeply to your left and right. Mathematicians say that a simple mountain pass has *Morse index one*: exactly one independent downhill direction.

In the zero-Weinberg-angle $\mathrm{SU}(2)$-Higgs model of the weak nuclear force, the static energy landscape has this exact valley-and-ridge geography [Man83]. Frans Klinkhamer and Nicholas Manton constructed the spherically symmetric saddle point sitting on the ridge and named it the *sphaleron* [KM84]. At the sphaleron's center, the Higgs field drops to zero while the weak gauge field twists around it like a hedgehog's spines; far away, both fields settle exponentially back to empty space.

For moderate Higgs-to-$W$ mass ratios $\rho = m_H / m_W$, numerical studies indicated that the sphaleron behaves like a clean index-one mountain pass [AKY89; BK90; CLMW90] (with [BK90] treating spherical perturbations only). What happens, however, if we dial the Higgs boson up to be twelve times heavier than the $W$ boson? Because the Higgs field becomes twelve times stiffer than the weak gauge field, it snaps back to its vacuum value over a tiny core radius while the gauge field still sprawls across a much wider halo. Figure 1 illustrates this sharp scale separation and where the sphaleron's energy is concentrated at the critical mass ratio $\rho_* \approx 12.0305$.

![Illustrative heavy-Higgs sphaleron profiles and radial energy density at $\rho_* \approx 12.0305$ (computed by float64 finite-difference Newton relaxation on $0 \le r \le 8$ with fixed outer boundary values $w(8) = -1$ and $h(8) = 1$, alongside the certified endpoint energies). Left: the Higgs field $h(r)$ (dashed vermilion) snaps from $0$ to $+1$ inside a tight core, while the gauge field $w(r)$ (solid blue) transitions much more slowly from $+1$ to $-1$. Right: the localized radial energy density splits into a sharp inner Higgs peak and a broader outer gauge shoulder.](../figures/fig1_profile_and_energy.png){width=96%}

<!-- audio-description
Two-panel figure on linear dimensionless radius axes illustrating the heavy-Higgs sphaleron at rho_* near 12.0305. Panel (a) shows the dashed vermilion Higgs profile h(r) rising steeply from 0 to +1 inside a narrow core and the solid blue gauge profile w(r) descending gradually from +1 to -1. Panel (b) shows the total radial energy density decomposed into an inner green dashed Higgs plus potential peak and an outer blue dash-dot gauge shoulder, with an inset quoting the certified endpoint energies.
-->

In 1989, Jutta Kunz and Yves Brihaye [KB89] and Laurence Yaffe [Yaf89] found numerically that right around $m_H / m_W \approx 12.03$, this tension makes the symmetric pass buckle sideways (further numerical comparisons of the one-doublet threshold near $\rho \approx 12.04$ appear in Kleihaus [Kle98]). A second independent perturbation direction (one that breaks the mirror-like parity symmetry $\Pi_0$ of the sphaleron) flattens out and turns downhill. Above that threshold, the classic sphaleron acquires Morse index two (two downhill directions), while a symmetric pair of lower-energy, parity-broken passes called *bisphalerons* peel off to either side.

# What a supercritical pitchfork means {#sec.pitchfork}

Think of pressing down gently on the top of a flexible vertical ruler. At small load, the straight ruler is the only equilibrium. As you push past a critical buckling load, the straight state becomes unstable sideways and two mirror-image bent shapes appear smoothly on the left and right. Because left-to-right mirror symmetry forbids any bias toward one side over the other, the bifurcation diagram has three prongs like a farmer's pitchfork.

In the heavy-Higgs sphaleron, the mass ratio $\rho = m_H / m_W$ plays the role of the load, and the mirror symmetry $\Pi_0$ forbids any cubic term in the reduced radial energy (normalized by $4\pi$) along the buckling mode $\varepsilon$:
$$\frac{\Delta E(\varepsilon; \rho)}{4\pi} = \frac{1}{2}\,\mu_1(\rho)\,\varepsilon^2 + E_{4,\mathrm{total}}\,\varepsilon^4 + O(\varepsilon^6).$$
Here $\mu_1(\rho)$ is the curvature of the energy along the second parity-breaking mode. For $\rho < \rho_*$, $\mu_1(\rho) > 0$, so the pass bends upward sideways. As $\rho$ crosses $\rho_*$, $\mu_1(\rho)$ passes strictly downward through zero.

Whether the new bisphaleron passes appear gently *above* $\rho_*$ at lower energy (a *supercritical* pitchfork) or snap violently *below* $\rho_*$ (a *subcritical* pitchfork) hinges entirely on the sign of the quartic coefficient $E_{4,\mathrm{total}}$. Computing that sign is subtle because the quartic coefficient is the sum of two competing effects: a positive direct quartic stiffening $E_{4,\mathrm{direct}} > 0$ plus a negative relaxation correction $E_{4,\mathrm{corr}} < 0$ caused by the sphaleron's symmetric core adjusting to accommodate the sideways twist. Only if the positive stiffening beats the negative relaxation ($E_{4,\mathrm{total}} = E_{4,\mathrm{direct}} + E_{4,\mathrm{corr}} > 0$) is the pitchfork supercritical.

Figure 2 shows both halves of the certified proof: on the left, the certified per-slab enclosure of $\mu_1(\rho)/m_W^2$ slices cleanly through zero inside the narrow rational window $\rho_* \in [12.03048, 12.03051]$ (with certified negative eigenvalue slope on the orange transition band $[12.0297, 12.0313]$); on the right, the certified quartic budget proves $E_{4,\mathrm{total}} \in [0.211468, 0.439028] > 0$, confirming supercritical bisphaleron creation with a wide margin.

![Left: the certified per-slab enclosure of $\mu_1(\rho)/m_W^2$ across all $1000$ exact rational slabs on $12.0 \le \rho \le 12.1$ (with piecewise-constant per-slab midpoint step curve) crosses zero once inside the orange monotone band $12.0297 \le \rho \le 12.0313$ (where $d(\mu_1/m_W^2)/d\rho \le -0.203155$) at $12.03048 \le \rho_* \le 12.03051$, separating the Morse index $1$ ($\rho \le \rho_*$) and index $2$ ($\rho > \rho_*$) regimes. Right: the certified Lyapunov-Schmidt quartic energy budget proves that positive direct stiffening $E_{4,\mathrm{direct}}$ outweighs negative core relaxation $E_{4,\mathrm{corr}}$, yielding $E_{4,\mathrm{total}} > 0.211 > 0$.](../figures/fig2_pitchfork_crossing.png){width=96%}

<!-- audio-description
Two-panel figure documenting the certified pitchfork bifurcation across rho from 12.0 to 12.1. Panel (a) plots the certified 1000-slab enclosure and piecewise-constant midpoint step curve of mu_1(rho)/m_W^2 crossing zero inside the orange monotone band [12.0297, 12.0313] at rho_* in [12.03048, 12.03051], separating Index 1 on the left from Index 2 on the right. Panel (b) plots the certified C99 brackets and independent Arb numerical diamonds for E_{4,direct} > 0, E_{4,corr} < 0, and E_{4,total} > 0.211 > 0.
-->

Because the pitchfork is strictly supercritical, each newly born bisphaleron just above $\rho_*$ retains the sphaleron's original mountain-pass downhill direction while the newly bifurcated sideways mode turns uphill along the branch and every other direction in three-dimensional space remains strictly uphill (aside from the six zero-cost spatial translations and internal rotations). Thus each bisphaleron inherits full three-dimensional Morse index one and sits strictly below the sphaleron in energy.

# Taming stiffness and infinitely many directions {#sec.taming}

Turning this physical picture into a mathematical theorem across the uncountable continuum $\rho \in [12.0, 12.1]$ requires clearing four hurdles that ordinary numerical computations cannot cross.

First, heavy-Higgs stiffness means a single shooting trajectory from $r = 0$ to $r = 12$ magnifies Higgs errors by roughly $e^{72} \approx 10^{31}$. The proof replaces single shooting with a $16$-leg, $60$-dimensional interval multiple-shooting method glued between an exact high-order power series near $r = 0$ and a stable-manifold contraction on $[12, \infty)$, covering $[12.0, 12.1]$ without gaps across $1000$ exact rational slabs linked at all $999$ shared junctions (with full $60$-dimensional uniqueness-box seam audits across every shard boundary).

Second, to verify that *no* hidden nonradial perturbation in three-dimensional space goes negative anywhere on $[12.0, 12.1]$, the proof factors out gauge redundancy via a positive ghost operator (analytic continuum proof in the paper paired with an abstract Hilbert-space ghost-splitting kernel checked in Lean 4) and decomposes all thirteen field components into grand-spin channels $K = 0, 1, 2, \dots$ and two parities. Every large channel $K \ge 5$ is proved strictly positive simultaneously by an analytic tail theorem (whose ordered-ring threshold is checked in Lean 4) once a single potential constant stays below $\frac{57}{4} - 4\sqrt{6} \approx 4.4520$; across all $1000$ slabs, our certified upper bound never exceeds $3.63412$. All six intermediate channels $K \in \{2, 3, 4\}$ pass Hardy-shifted matrix positivity ($r^2 V + \frac{1}{4} I > 0$ on $(0, 12]$) paired with tail positivity on $[12, \infty)$, $K = 0$ odd stays strictly above $+0.90\,m_W^2$, and the two $K = 1$ channels carry exactly the six physical symmetry zero modes with a uniform gap of at least $+0.50\,m_W^2$ (giving total physical kernel dimension $6$ away from $\rho_*$ and $7$ right at $\rho_*$).

Third, to prove that the crossing point $\rho_*$ is *unique*, the certifier encloses the crossing eigenmode directly via $30$-dimensional interval shooting and integrates the exact Hellmann-Feynman derivative $d(\mu_1/m_W^2)/d\rho$, certifying that it stays strictly below $-0.203155$ across the entire transition band $[12.0297, 12.0313]$.

Fourth, to bound the relaxation term $E_{4,\mathrm{corr}} = -\frac{1}{2}\langle f_2, H_+^{-1} f_2 \rangle$ without solving the infinite-dimensional linear PDE $H_+ y_* = -f_2$ exactly, the proof uses a coercive Hilbert-space residual sandwich (whose abstract algebraic inequality is checked in Lean 4, while its continuum instantiation is proved analytically in the paper): any smooth approximate solution $\tilde{y}$ traps $E_{4,\mathrm{corr}}$ between an upper Ritz bound and a lower bound penalized by $\|H_+ \tilde{y} + f_2\|_{L^2}^2 / (2\delta_+)$ using the certified gap $\delta_+ = 0.90\,m_W^2$.

# How the verification stack locks down every step {#sec.stack}

Every numerical bound in the proof is produced by a standalone strict-C99 interval certifier using hardware directed rounding with zero external math library (`libm`) calls [Moo66; Tuc11]. Disassembly audits verify zero fused multiply-add, hardware square-root, or x87 instructions; `-O0`, `-O2`, and UndefinedBehaviorSanitizer runs produce byte-for-byte identical raw hexadecimal logs (including full $20$-shard `-O0 == -O2 == UBSan` parity across all $1000$ slabs with $1140/1140$ $60$-dimensional seam uniqueness-box checks); and $10/10$ deliberately falsified sabotage claims are rejected with their exact expected error codes. An exact zero-floating-point SymPy script verifies all $140$ matrix entries of the angular blocks and the full five-component bisphaleron energy expansion parsed directly from the C headers with zero residual; an independent $28$-digit Arb Chebyshev program numerically cross-checks all $18$ endpoint and bifurcation quantities inside the C99 brackets; a standalone Lean 4.36.0 project checks the abstract algebraic identities, ordered-ring $K \ge 5$ tail threshold, abstract Hilbert-space ghost-splitting theorem, uniqueness-by-monotonicity lemma, and abstract coercive residual sandwich with zero `sorry` and standard axioms only; and the continuum Sobolev, elliptic regularity, Riccati, and Lyapunov-Schmidt bridges are proved analytically in the research paper.

# Read the research paper {#sec.read-paper .unnumbered}

This introduction accompanies the research paper *Certified Supercritical Pitchfork Bifurcation and Full Three-Dimensional Morse Index Transition of the Heavy-Higgs Electroweak Sphaleron* by Michaël Perreault (version 1.0, December 2026), which contains all formal statements, complete analytic proofs, exact hexadecimal and outward rational tables, the standalone C99 certifier, the SymPy and Arb cross-checks, the Lean 4.36.0 library, and the verification archive (target public repository: https://github.com/mik-tf/electroweak-sphaleron-heavy-higgs-pitchfork).

# Use of AI {#sec.ai .unnumbered}

Gemini (Google), ChatGPT (OpenAI) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# References {#sec.refs .unnumbered}

- **[AKY89]** T. Akiba, H. Kikuchi, T. Yanagida, *Free energy of the sphaleron in the Weinberg-Salam model*, Phys. Rev. D **40** (1989), no. 2, 588-600, doi:10.1103/PhysRevD.40.588.
- **[BK90]** Y. Brihaye, J. Kunz, *Normal modes around the SU(2) sphalerons*, Phys. Lett. B **249** (1990), no. 1, 90-96, doi:10.1016/0370-2693(90)90531-A.
- **[CLMW90]** L. Carson, X. Li, L. McLerran, R.-T. Wang, *Exact computation of the small-fluctuation determinant around a sphaleron*, Phys. Rev. D **42** (1990), no. 6, 2127-2143, doi:10.1103/PhysRevD.42.2127.
- **[KB89]** J. Kunz, Y. Brihaye, *New sphalerons in the Weinberg-Salam theory*, Phys. Lett. B **216** (1989), no. 3-4, 353-359, doi:10.1016/0370-2693(89)91130-1.
- **[Kle98]** B. Kleihaus, *Energy barrier in the two-Higgs model*, arXiv:hep-ph/9808295 (1998, revised 1999).
- **[KM84]** F. R. Klinkhamer, N. S. Manton, *A saddle-point solution in the Weinberg-Salam theory*, Phys. Rev. D **30** (1984), no. 10, 2212-2220, doi:10.1103/PhysRevD.30.2212.
- **[Man83]** N. S. Manton, *Topology in the Weinberg-Salam theory*, Phys. Rev. D **28** (1983), no. 8, 2019-2026, doi:10.1103/PhysRevD.28.2019.
- **[Moo66]** R. E. Moore, *Interval Analysis*, Prentice-Hall, Englewood Cliffs, NJ, 1966.
- **[Tuc11]** W. Tucker, *Validated Numerics: A Short Introduction to Rigorous Computations*, Princeton University Press, Princeton, NJ, 2011.
- **[Yaf89]** L. G. Yaffe, *Static solutions of SU(2)-Higgs theory*, Phys. Rev. D **40** (1989), no. 10, 3463-3473, doi:10.1103/PhysRevD.40.3463.
