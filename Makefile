# Heavy Higgs Electroweak Sphaleron Pitchfork Bifurcation (rho in [12.0, 12.1])
# Build and verify strict-C99 directed-rounding certifier (-O2, -O0, UBSan parity,
# per-binary zero-FMA/zero-x87/zero-hwsqrt/zero-libm instruction audit), exact SymPy
# symbolic verification, independent 28-digit Arb cross-check, Lean 4.36.0 kernel,
# Okabe-Ito figures, and mdtexpdf manuscripts.

CC ?= gcc
CFLAGS_COMMON = -std=c99 -pedantic-errors -Wall -Wextra -Werror -fno-fast-math \
                -ffp-contract=off -frounding-math -mno-fma -mno-80387 -fno-builtin
PYTHON ?= python3
MDTEXPDF ?= mdtexpdf
SLABS ?= 1000
SHELL := /bin/bash

.PHONY: all c99 ubsan disasm parity parity-full seam-audit points sabotage selftest slabs python lean figures pdf verify-sums clean

# `make all` runs the fast full-stack verification suite (endpoints, crossing window,
# 10/10 sabotage, disassembly, 3-way -O0/-O2/UBSan parity on points/sabotage/crossing
# [300, 311), exact SymPy symbolic verification, 28-digit Arb cross-check, Lean 4
# build/leanchecker/axiom audit, figures, PDFs, and SHA-256 verification).
# Run `make slabs` or `make parity-full` to replay the full continuous 1000-slab sweep.
all: c99 points sabotage selftest disasm parity python lean figures pdf verify-sums

c99: code/sph_cert_O2 code/sph_cert_O0

code/sph_cert_O2: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h code/sph_pitchfork.h
	$(CC) $(CFLAGS_COMMON) -O2 -o $@ code/sph_cert.c

code/sph_cert_O0: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h code/sph_pitchfork.h
	$(CC) $(CFLAGS_COMMON) -O0 -o $@ code/sph_cert.c

code/sph_cert_ubsan: code/sph_cert.c code/sph_interval.h code/sph_blocks.h code/sph_profile.h code/sph_spectral.h code/sph_pitchfork.h
	$(CC) $(CFLAGS_COMMON) -O1 -g -fsanitize=undefined -fno-sanitize-recover=all -o $@ code/sph_cert.c

ubsan: code/sph_cert_ubsan
	@set -euo pipefail; \
	./code/sph_cert_ubsan --points > /dev/null; \
	./code/sph_cert_ubsan --sabotage > /dev/null; \
	./code/sph_cert_ubsan --slabs $(SLABS) 300 311 > /dev/null

disasm: code/sph_cert_O2 code/sph_cert_O0 code/sph_cert_ubsan
	@set -euo pipefail; \
	FMA_RE=':[[:space:]]+vfn?m(add|sub)'; \
	HWSQRT_RE=':[[:space:]]+v?sqrt[sp][sd]'; \
	X87_RE=':[[:space:]]+f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)([[:space:]]|[a-z0-9]*[[:space:]]|$$)'; \
	printf '  401000:\tvfmadd213sd %%xmm0,%%xmm1,%%xmm2\n' | grep -qE "$$FMA_RE"; \
	printf '  401004:\tsqrtsd %%xmm0,%%xmm1\n' | grep -qE "$$HWSQRT_RE"; \
	printf '  401008:\tfldl   (%%rax)\n' | grep -qE "$$X87_RE"; \
	for bin in code/sph_cert_O0 code/sph_cert_O2 code/sph_cert_ubsan; do \
	  dis="$$(objdump -d --no-show-raw-insn "$$bin")"; \
	  ldd_out="$$(ldd "$$bin")"; \
	  nm_out="$$(nm -u "$$bin")"; \
	  fma_rc=0; fma="$$(printf '%s\n' "$$dis" | grep -cE "$$FMA_RE")" || fma_rc=$$?; \
	  if [ "$$fma_rc" -gt 1 ]; then echo "FAIL: grep FMA on $$bin (rc=$$fma_rc)" >&2; exit "$$fma_rc"; fi; \
	  hwsqrt_rc=0; hwsqrt="$$(printf '%s\n' "$$dis" | grep -cE "$$HWSQRT_RE")" || hwsqrt_rc=$$?; \
	  if [ "$$hwsqrt_rc" -gt 1 ]; then echo "FAIL: grep hwsqrt on $$bin (rc=$$hwsqrt_rc)" >&2; exit "$$hwsqrt_rc"; fi; \
	  x87_rc=0; x87="$$(printf '%s\n' "$$dis" | grep -cE "$$X87_RE")" || x87_rc=$$?; \
	  if [ "$$x87_rc" -gt 1 ]; then echo "FAIL: grep x87 on $$bin (rc=$$x87_rc)" >&2; exit "$$x87_rc"; fi; \
	  libm_rc=0; ldd_libm="$$(printf '%s\n' "$$ldd_out" | grep -c 'libm')" || libm_rc=$$?; \
	  if [ "$$libm_rc" -gt 1 ]; then echo "FAIL: grep ldd libm on $$bin (rc=$$libm_rc)" >&2; exit "$$libm_rc"; fi; \
	  sym_rc=0; libm_syms="$$(printf '%s\n' "$$nm_out" | grep -cE ' (sin|cos|tan|exp|log|pow|sqrt|fabs|floor|ceil|fma|atan|asin|acos)@')" || sym_rc=$$?; \
	  if [ "$$sym_rc" -gt 1 ]; then echo "FAIL: grep nm libm on $$bin (rc=$$sym_rc)" >&2; exit "$$sym_rc"; fi; \
	  echo "$$bin: FMA=$$fma hwsqrt=$$hwsqrt x87=$$x87 ldd_libm=$$ldd_libm libm_undef_syms=$$libm_syms"; \
	  if [ "$$fma" != "0" ]; then echo "FAIL: $$bin FMA=$$fma" >&2; exit 1; fi; \
	  if [ "$$hwsqrt" != "0" ]; then echo "FAIL: $$bin hwsqrt=$$hwsqrt" >&2; exit 1; fi; \
	  if [ "$$x87" != "0" ]; then echo "FAIL: $$bin x87=$$x87" >&2; exit 1; fi; \
	  if [ "$$libm_syms" != "0" ]; then echo "FAIL: $$bin libm_undef_syms=$$libm_syms" >&2; exit 1; fi; \
	  if [ "$$bin" != "code/sph_cert_ubsan" ] && [ "$$ldd_libm" != "0" ]; then echo "FAIL: $$bin ldd_libm=$$ldd_libm" >&2; exit 1; fi; \
	done

points: code/sph_cert_O2
	./code/sph_cert_O2 --points

sabotage: code/sph_cert_O2
	./code/sph_cert_O2 --sabotage

selftest:
	$(PYTHON) code/replay_c99.py --selftest --out build_selftest

slabs: code/sph_cert_O2
	./code/sph_cert_O2 --slabs $(SLABS) 0 $(SLABS)

parity: disasm
	@set -euo pipefail; \
	mkdir -p build_parity; \
	./code/sph_cert_O0 --points > build_parity/points_O0.txt; \
	./code/sph_cert_O2 --points > build_parity/points_O2.txt; \
	./code/sph_cert_ubsan --points > build_parity/points_ubsan.txt; \
	diff -u build_parity/points_O0.txt build_parity/points_O2.txt; \
	diff -u build_parity/points_O2.txt build_parity/points_ubsan.txt; \
	./code/sph_cert_O0 --sabotage > build_parity/sabotage_O0.txt; \
	./code/sph_cert_O2 --sabotage > build_parity/sabotage_O2.txt; \
	./code/sph_cert_ubsan --sabotage > build_parity/sabotage_ubsan.txt; \
	diff -u build_parity/sabotage_O0.txt build_parity/sabotage_O2.txt; \
	diff -u build_parity/sabotage_O2.txt build_parity/sabotage_ubsan.txt; \
	./code/sph_cert_O0 --slabs $(SLABS) 300 311 > build_parity/cross_O0.txt; \
	./code/sph_cert_O2 --slabs $(SLABS) 300 311 > build_parity/cross_O2.txt; \
	./code/sph_cert_ubsan --slabs $(SLABS) 300 311 > build_parity/cross_ubsan.txt; \
	diff -u build_parity/cross_O0.txt build_parity/cross_O2.txt; \
	diff -u build_parity/cross_O2.txt build_parity/cross_ubsan.txt; \
	echo "3-WAY FAST PARITY PASS (-O0 == -O2 == UBSan on points, sabotage, crossing [300, 311))"

parity-full: disasm
	@set -euo pipefail; \
	mkdir -p build_parity; \
	./code/sph_cert_O0 --slabs $(SLABS) 0 $(SLABS) > build_parity/slabs_O0.txt; \
	./code/sph_cert_O2 --slabs $(SLABS) 0 $(SLABS) > build_parity/slabs_O2.txt; \
	./code/sph_cert_ubsan --slabs $(SLABS) 0 $(SLABS) > build_parity/slabs_ubsan.txt; \
	diff -u build_parity/slabs_O0.txt build_parity/slabs_O2.txt; \
	diff -u build_parity/slabs_O2.txt build_parity/slabs_ubsan.txt; \
	sha256sum build_parity/slabs_O0.txt build_parity/slabs_O2.txt build_parity/slabs_ubsan.txt; \
	echo "FULL 3-WAY $(SLABS)-SLAB PARITY PASS (-O0 == -O2 == UBSan)"

seam-audit: code/sph_cert_O2
	$(PYTHON) code/replay_c99.py --seam-audit --out build_seam

python:
	@set -euo pipefail; \
	mkdir -p build_python; \
	$(PYTHON) code/verify_blocks_symbolic.py > build_python/symbolic_check.txt; \
	diff -u results/symbolic_check.txt build_python/symbolic_check.txt; \
	$(PYTHON) code/verify_arb.py > build_python/arb_crosscheck.txt; \
	echo "PYTHON CHECKS PASS (outputs written to build_python/)"

lean:
	@set -euo pipefail; \
	cd lean; \
	lake env lean --version; \
	lake build; \
	for m in Pitchfork.Algebra Pitchfork.TailBound Pitchfork.GhostSplit Pitchfork.Bifurcation Pitchfork; do \
	  lake env leanchecker "$$m"; \
	  echo "leanchecker $$m: PASS (exit 0)"; \
	done; \
	if grep -rnE '^\s*(axiom|opaque)\b|\bnative_decide\b' Pitchfork/ Pitchfork.lean; then \
	  echo "FAIL: forbidden axiom/opaque/native_decide declaration in Lean sources" >&2; exit 1; \
	fi; \
	axiom_out="$$(printf '%s\n' \
	  'import Pitchfork' \
	  '#print axioms Pitchfork.twoT_skew' \
	  '#print axioms Pitchfork.twoR_skew' \
	  '#print axioms Pitchfork.comm_twoT_01' \
	  '#print axioms Pitchfork.comm_twoT_12' \
	  '#print axioms Pitchfork.comm_twoT_20' \
	  '#print axioms Pitchfork.comm_twoR_01' \
	  '#print axioms Pitchfork.comm_twoR_12' \
	  '#print axioms Pitchfork.comm_twoR_20' \
	  '#print axioms Pitchfork.comm_twoT_twoR' \
	  '#print axioms Pitchfork.higgs_gf_identity' \
	  '#print axioms Pitchfork.custodial_vac_cancel' \
	  '#print axioms Pitchfork.custodial_cov_deriv_vac' \
	  '#print axioms Pitchfork.higgs_Tperp_sq_eq_half' \
	  '#print axioms Pitchfork.gauge_Tperp_le_two' \
	  '#print axioms Pitchfork.gauge_Tperp_attains_two' \
	  '#print axioms Pitchfork.block_dims_sum' \
	  '#print axioms Pitchfork.max_block_dim_le_seven' \
	  '#print axioms Pitchfork.minL_casimir_ge_12' \
	  '#print axioms Pitchfork.Q_k0e_exact' \
	  '#print axioms Pitchfork.Q_k0o_exact' \
	  '#print axioms Pitchfork.Q_k1e_exact' \
	  '#print axioms Pitchfork.Q_k1o_exact' \
	  '#print axioms Pitchfork.Q_k2e_exact' \
	  '#print axioms Pitchfork.translation_zero_mode_components' \
	  '#print axioms Pitchfork.tail_margin_K5_int' \
	  '#print axioms Pitchfork.OrderedRing.add_zero' \
	  '#print axioms Pitchfork.OrderedRing.mul_one' \
	  '#print axioms Pitchfork.OrderedRing.right_distrib' \
	  '#print axioms Pitchfork.OrderedRing.mul_zero' \
	  '#print axioms Pitchfork.OrderedRing.zero_mul' \
	  '#print axioms Pitchfork.OrderedRing.neg_mul' \
	  '#print axioms Pitchfork.OrderedRing.mul_neg' \
	  '#print axioms Pitchfork.OrderedRing.neg_neg' \
	  '#print axioms Pitchfork.OrderedRing.neg_mul_neg' \
	  '#print axioms Pitchfork.OrderedRing.neg_add' \
	  '#print axioms Pitchfork.OrderedRing.add_le_add_right' \
	  '#print axioms Pitchfork.OrderedRing.add_le_add' \
	  '#print axioms Pitchfork.OrderedRing.add_lt_add_right' \
	  '#print axioms Pitchfork.OrderedRing.sub_nonneg_of_le' \
	  '#print axioms Pitchfork.OrderedRing.sub_pos_of_lt' \
	  '#print axioms Pitchfork.OrderedRing.le_of_sub_nonneg' \
	  '#print axioms Pitchfork.OrderedRing.lt_of_sub_pos' \
	  '#print axioms Pitchfork.OrderedRing.mul_le_mul_of_nonneg_left' \
	  '#print axioms Pitchfork.OrderedRing.mul_lt_mul_of_pos_left' \
	  '#print axioms Pitchfork.OrderedRing.sq_nonneg' \
	  '#print axioms Pitchfork.OrderedRing.sq_le_sq' \
	  '#print axioms Pitchfork.OrderedRing.sq_lt_sq' \
	  '#print axioms Pitchfork.OrderedRing.lt_of_sq_lt_sq' \
	  '#print axioms Pitchfork.OrderedRing.le_of_sq_le_sq' \
	  '#print axioms Pitchfork.OrderedRing.ofNat_add' \
	  '#print axioms Pitchfork.OrderedRing.ofNat_mul' \
	  '#print axioms Pitchfork.OrderedRing.ofNat_nonneg' \
	  '#print axioms Pitchfork.OrderedRing.ofNat_pos' \
	  '#print axioms Pitchfork.OrderedRing.ofNat_lt_ofNat' \
	  '#print axioms Pitchfork.OrderedRing.tail_threshold_all_K_ge_5' \
	  '#print axioms Pitchfork.OrderedRing.reverse_triangle_quad' \
	  '#print axioms Pitchfork.GhostSplitData.Qgf_on_phys' \
	  '#print axioms Pitchfork.GhostSplitData.Qgf_pi_p' \
	  '#print axioms Pitchfork.GhostSplitData.kernel_eq_phys' \
	  '#print axioms Pitchfork.GhostSplitData.neg_mode_projects_neg' \
	  '#print axioms Pitchfork.GhostSplitData.neg_subspace_injective' \
	  '#print axioms Pitchfork.unique_zero_of_strict_decreasing' \
	  '#print axioms Pitchfork.ResidualSandwichData.eHe_nonneg' \
	  '#print axioms Pitchfork.ResidualSandwichData.upper_bound' \
	  '#print axioms Pitchfork.ResidualSandwichData.delta_eHe_le_rr' \
	  '#print axioms Pitchfork.ResidualSandwichData.lower_bound' \
	  '#print axioms Pitchfork.ResidualSandwichData.supercritical_E4_pos' \
	  '#print axioms Pitchfork.c1_margin_int' \
	  | lake env lean --stdin)"; \
	printf '%s\n' "$$axiom_out"; \
	audited="$$(printf '%s\n' "$$axiom_out" | grep -c "^'Pitchfork\.")"; \
	zero_ax="$$(printf '%s\n' "$$axiom_out" | grep -c 'does not depend on any axioms')"; \
	if [ "$$audited" != "68" ]; then echo "FAIL: expected 68 audited public theorems, got $$audited" >&2; exit 1; fi; \
	if printf '%s\n' "$$axiom_out" | grep -E 'sorryAx|Lean\.ofReduceBool|Lean\.trustCompiler'; then \
	  echo "FAIL: non-standard axiom detected" >&2; exit 1; fi; \
	echo "LEAN AXIOM AUDIT PASS (68/68 public theorems audited, $$zero_ax/68 zero-axiom, standard axioms only)"

figures:
	$(PYTHON) figures/make_figures.py

pdf:
	@set -euo pipefail; \
	"$(MDTEXPDF)" convert --read-metadata paper.md electroweak-sphaleron-heavy-higgs-pitchfork.pdf; \
	(cd intro && "$(MDTEXPDF)" convert --read-metadata intro.md intro.pdf)

verify-sums:
	sha256sum -c results/SHA256SUMS

clean:
	rm -rf code/sph_cert_O2 code/sph_cert_O0 code/sph_cert_ubsan build_selftest build_parity build_python build_seam
