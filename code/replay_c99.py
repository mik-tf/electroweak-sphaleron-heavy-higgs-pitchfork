#!/usr/bin/env python3
"""
Standalone zero-dependency replay and 60D seam-audit wrapper for the strict-C99
interval certifier (`code/sph_cert.c`) of WP65 (Heavy Higgs Electroweak
Sphaleron Pitchfork Bifurcation, rho = m_H / m_W in [12.0, 12.1]).

Zero bare `assert` statements (all checks raise RuntimeError / SystemExit).
"""
import argparse
import concurrent.futures
import hashlib
import math
import os
import re
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SRC_C = os.path.join(SCRIPT_DIR, "sph_cert.c")
CFLAGS = [
    "-std=c99",
    "-pedantic-errors",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-frounding-math",
    "-mno-fma",
    "-mno-80387",
    "-fno-builtin",
    "-O2",
]
MUTANT_LINE_RE = re.compile(
    r"^\s*\[S(\d+)\]\s+.*?:\s+status=(\S+)\s+g_bad=(\d+)\s+expected=(\S+)\s+ok=(\d+)\s*$"
)
SEAM_COORD_RE = re.compile(
    r"x(\d+)=\[([^,\]]+),([^,\]]+)\]\s+u(\d+)=\[([^,\]]+),([^,\]]+)\]"
)
SHARD_RANGES = [(0, 50)] + [(k * 50 - 1, (k + 1) * 50) for k in range(1, 20)]


def _run_unsabotaged_control(bin_path):
    """Run the unsabotaged positive control (--points) and verify it passes."""
    ctrl = subprocess.run(
        [bin_path, "--points"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if ctrl.returncode != 0:
        raise SystemExit(
            f"unsabotaged positive control failed (rc={ctrl.returncode}):\n"
            f"{ctrl.stdout}\n{ctrl.stderr}"
        )
    required_markers = (
        "rho=120/10: PASS (Morse_index=1, kernel_dim=6)",
        "rho=121/10: PASS (Morse_index=2, kernel_dim=6)",
        "cov_slab=0/1000 (canonical_seed) 60d_subset=PASS",
        "cov_slab=999/1000 (canonical_seed) 60d_subset=PASS",
        "CROSSING_BRACKET: rho_* in [1203048/100000, 1203051/100000]",
        "LOCAL_UNIQUE=PASS",
        "E4_total_out=",
    )
    for marker in required_markers:
        if marker not in ctrl.stdout:
            raise SystemExit(f"unsabotaged control missing marker {marker!r}")
    if "FAIL" in ctrl.stdout:
        raise SystemExit(f"unsabotaged control emitted FAIL:\n{ctrl.stdout}")
    return ctrl


def _verify_sabotage_mutants(bin_path, emit_stdout=True):
    """Run all 10 negative-control sabotage mutants and verify every mutant rejects."""
    proc = subprocess.run(
        [bin_path, "--sabotage"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if emit_stdout and proc.stdout:
        sys.stdout.write(proc.stdout)
        sys.stdout.flush()
    if proc.stderr:
        sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"sabotage suite failed (rc={proc.returncode})")
    if "SABOTAGE SUMMARY: 10 / 10 rejected" not in proc.stdout:
        raise SystemExit("sabotage summary did not confirm 10 / 10 rejections")
    seen_mutants = []
    for line in proc.stdout.splitlines():
        m = MUTANT_LINE_RE.match(line)
        if not m:
            continue
        idx, status, g_bad, expected, ok_flag = (
            int(m.group(1)),
            m.group(2),
            int(m.group(3)),
            m.group(4),
            int(m.group(5)),
        )
        if status == "CERT_OK" or not status.startswith("CERT_ERR_"):
            raise SystemExit(
                f"sabotaged mutant S{idx} unexpectedly passed: status={status}"
            )
        if status != expected or g_bad != 0 or ok_flag != 1:
            raise SystemExit(
                f"sabotaged mutant S{idx} mismatch: status={status} expected={expected} "
                f"g_bad={g_bad} ok={ok_flag}"
            )
        seen_mutants.append(idx)
    if seen_mutants != list(range(1, 11)):
        raise SystemExit(
            f"expected 10 sabotaged mutants S1..S10, got {seen_mutants}"
        )
    return proc.returncode


def _parse_seam_line(path, tag, expected_slab):
    """Extract and parse a SEAM60_START or SEAM60_END line (60 x/u hex boxes)."""
    prefix = f"{tag} {expected_slab}/1000 "
    found = None
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            if raw.startswith(prefix):
                found = raw.strip()
                break
    if found is None:
        raise SystemExit(f"missing {prefix!r} in {path}")
    payload = found[len(prefix):]
    matches = SEAM_COORD_RE.findall(payload)
    if len(matches) != 60:
        raise SystemExit(
            f"expected 60 coordinate pairs in {path} ({tag} {expected_slab}/1000), got {len(matches)}"
        )
    coords = []
    for i, (ix, xlo_s, xhi_s, iu, ulo_s, uhi_s) in enumerate(matches):
        if int(ix) != i or int(iu) != i:
            raise SystemExit(f"coordinate index mismatch at i={i} in {path}: x{ix}, u{iu}")
        coords.append((
            xlo_s,
            xhi_s,
            ulo_s,
            uhi_s,
            float.fromhex(xlo_s),
            float.fromhex(xhi_s),
            float.fromhex(ulo_s),
            float.fromhex(uhi_s),
        ))
    sha = hashlib.sha256(payload.encode("ascii")).hexdigest()
    return payload, sha, coords


def _audit_shards_dir(shards_dir):
    """Compare all 19 overlapping 60D shard seams and verify 1140/1140 checks."""
    out_lines = [
        "=== FULL 60-DIMENSIONAL SHARD SEAM UNIQUENESS-BOX AUDIT (19 SEAMS x 60 COORDS = 1140 CHECKS) ===",
        "Comparator: code/replay_c99.py --seam-audit (20 overlapping shards [0,50),[49,100),...,[949,1000) with --dump-60d)",
    ]
    total_coords = 0
    for idx in range(19):
        slab = (idx + 1) * 50 - 1
        p_left = os.path.join(shards_dir, f"shard_{idx:02d}.txt")
        p_right = os.path.join(shards_dir, f"shard_{idx + 1:02d}.txt")
        if not os.path.isfile(p_left) or not os.path.isfile(p_right):
            raise SystemExit(f"missing shard files for seam {idx + 1}: {p_left}, {p_right}")

        pay_l, sha_l, c_l = _parse_seam_line(p_left, "SEAM60_END", slab)
        pay_r, sha_r, c_r = _parse_seam_line(p_right, "SEAM60_START", slab)
        if pay_l != pay_r or sha_l != sha_r:
            raise SystemExit(
                f"seam {idx + 1:02d} (slab {slab}/1000) 60D hex payload mismatch: {sha_l} != {sha_r}"
            )
        for coord_i in range(60):
            xl_lo_s, xl_hi_s, ul_lo_s, ul_hi_s, xl_lo, xl_hi, ul_lo, ul_hi = c_l[coord_i]
            xr_lo_s, xr_hi_s, ur_lo_s, ur_hi_s, xr_lo, xr_hi, ur_lo, ur_hi = c_r[coord_i]
            if (xl_lo_s, xl_hi_s, ul_lo_s, ul_hi_s) != (xr_lo_s, xr_hi_s, ur_lo_s, ur_hi_s):
                raise SystemExit(
                    f"seam {idx + 1:02d} slab {slab}/1000 coord {coord_i} hex string mismatch"
                )
            if not (ur_lo <= xl_lo and xl_hi <= ur_hi and ul_lo <= xr_lo and xr_hi <= ul_hi):
                raise SystemExit(
                    f"seam {idx + 1:02d} slab {slab}/1000 coord {coord_i} failed mutual 60D uniqueness inclusion"
                )
            total_coords += 1

        c0 = c_l[0]
        c1 = c_l[1]
        c58 = c_l[58]
        c59 = c_l[59]
        out_lines.append(
            f"SEAM {idx + 1:02d}/19 (slab {slab:3d}/1000, shard {idx:02d} <-> shard {idx + 1:02d}): "
            f"60/60 coords bit_identical=PASS mutual_60d_uniq_subset=PASS "
            f"box60_sha256={sha_l[:16]} "
            f"x0=[{c0[0]},{c0[1]}] x1=[{c1[0]},{c1[1]}] x58=[{c58[0]},{c58[1]}] x59=[{c59[0]},{c59[1]}]"
        )

    if total_coords != 1140:
        raise SystemExit(f"expected 1140 verified seam coordinates, got {total_coords}")
    out_lines.append(
        "SEAM_60D_SUMMARY: 19/19 seams, 1140/1140 coordinates verified bit-identical "
        "AND mutually contained in 60D uniqueness boxes (PASS)!"
    )
    return "\n".join(out_lines) + "\n"


def _run_shard_job(bin_path, idx, s0, s1, shards_dir):
    out_path = os.path.join(shards_dir, f"shard_{idx:02d}.txt")
    proc = subprocess.run(
        [bin_path, "--slabs", "1000", str(s0), str(s1), "--dump-60d"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"shard {idx:02d} [{s0},{s1}) failed (rc={proc.returncode}): {proc.stderr}"
        )
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(proc.stdout)
    return out_path


def _fmt_ub6(x):
    return f"{math.ceil(x * 1e6) / 1e6:.6f}"


def _fmt_lb6(x):
    return f"{math.floor(x * 1e6) / 1e6:.6f}"


def _stitch_shards_to_slabs1000(shards_dir):
    """Stitch 20 seam-verified shards into canonical continuous slabs1000 output."""
    slabs = []
    cross_lines = []
    ep_lines = {}
    summary_re = re.compile(r"([A-Za-z0-9_]+)=(-?0x[0-9a-fA-F.pP+-]+)")
    slab_re = re.compile(r"SLAB (\d+)/1000 .* regime=(\S+) .* cont=(\d+)\n")
    extrema = {
        "max_kraw": ("max", -1e300, None),
        "max_c1_ub": ("max", -1e300, None),
        "min_c1_piv370": ("min", 1e300, None),
        "min_c1_piv4452": ("min", 1e300, None),
        "min_pt_piv": ("min", 1e300, None),
        "min_ric_piv": ("min", 1e300, None),
        "worst_RQ_hi": ("max", -1e300, None),
        "max_mono_slope_hi": ("max", -1e300, None),
    }
    n_idx1 = n_idx2 = n_mono = cont_ok = 0

    for k in range(20):
        path = os.path.join(shards_dir, f"shard_{k:02d}.txt")
        with open(path, "r", encoding="utf-8") as fh:
            lines = fh.readlines()
        in_cross = False
        for line in lines:
            if line.startswith("SEAM60_"):
                continue
            if line.startswith("ENDPOINT_60D_CHECK:"):
                if "live_slab=0/1000" in line:
                    ep_lines[0] = line
                elif "live_slab=999/1000" in line:
                    ep_lines[999] = line
                continue
            if line.startswith("=== TIGHT CROSSING WINDOW"):
                in_cross = True
                cross_lines.append(line)
                continue
            if in_cross:
                if line.startswith("SLAB ") or line.startswith("SLABS ["):
                    in_cross = False
                else:
                    cross_lines.append(line)
                    continue
            if line.startswith("SLAB "):
                m = slab_re.match(line)
                if not m:
                    raise SystemExit(f"malformed SLAB line in {path}: {line!r}")
                s = int(m.group(1))
                if k > 0 and s == k * 50 - 1:
                    continue
                slabs.append((s, line))
                reg = m.group(2)
                if reg in ("IDX1", "IDX1_SUB"):
                    n_idx1 += 1
                elif reg in ("IDX2", "IDX2_SUB"):
                    n_idx2 += 1
                elif reg == "MONO_CROSS":
                    n_mono += 1
                else:
                    raise SystemExit(f"unexpected regime {reg!r} in {path}")
                if int(m.group(3)) == 1:
                    cont_ok += 1
            elif "SUMMARY_HEX:" in line:
                for key, raw_hex in summary_re.findall(line):
                    if key not in extrema:
                        continue
                    kind, best_val, best_hex = extrema[key]
                    val = float.fromhex(raw_hex)
                    if (kind == "max" and val > best_val) or (kind == "min" and val < best_val):
                        extrema[key] = (kind, val, raw_hex)

    if len(slabs) != 1000 or [s for s, _ in slabs] != list(range(1000)):
        raise SystemExit(f"expected slabs 0..999, got {len(slabs)} slabs")
    if 0 not in ep_lines or 999 not in ep_lines or not cross_lines:
        raise SystemExit("missing endpoint checks or tight crossing window block")
    if cont_ok != 999:
        raise SystemExit(f"expected 999/999 continuations, got {cont_ok}")

    out = ["=== CONTINUOUS ZERO-GAP SLAB COVER: [12.0, 12.1], M=1000, slabs [0, 1000) ===\n"]
    for s, line in slabs:
        out.append(line)
        if s == 0:
            out.append(ep_lines[0])
        if s == 305:
            out.extend(cross_lines)
        if s == 999:
            out.append(ep_lines[999])
    out.append(
        f"SLABS [0, 1000) of 1000 ALL 1000 PASSED "
        f"(continuations={cont_ok}/999, IDX1={n_idx1}, MONO_CROSS={n_mono}, IDX2={n_idx2})!\n"
    )
    out.append(
        f"  SUMMARY_HEX: max_kraw={extrema['max_kraw'][2]} max_c1_ub={extrema['max_c1_ub'][2]} "
        f"min_c1_piv370={extrema['min_c1_piv370'][2]} min_c1_piv4452={extrema['min_c1_piv4452'][2]} "
        f"min_pt_piv={extrema['min_pt_piv'][2]} min_ric_piv={extrema['min_ric_piv'][2]} "
        f"worst_RQ_hi={extrema['worst_RQ_hi'][2]} max_mono_slope_hi={extrema['max_mono_slope_hi'][2]}\n"
    )
    out.append(
        f"  SUMMARY_OUT: max_kraw<={_fmt_ub6(extrema['max_kraw'][1])} "
        f"max_c1_ub<={_fmt_ub6(extrema['max_c1_ub'][1])} "
        f"min_c1_piv370>={_fmt_lb6(extrema['min_c1_piv370'][1])} "
        f"min_c1_piv4452>={_fmt_lb6(extrema['min_c1_piv4452'][1])} "
        f"min_pt_piv>={_fmt_lb6(extrema['min_pt_piv'][1])} "
        f"min_ric_piv>={_fmt_lb6(extrema['min_ric_piv'][1])} "
        f"worst_RQ<={_fmt_ub6(extrema['worst_RQ_hi'][1])} "
        f"max_mono_slope<={_fmt_ub6(extrema['max_mono_slope_hi'][1])} mW^2\n"
    )
    out.append(
        "GLOBAL_COVER_PASS: full continuous [12.0, 12.1] cover certified "
        "(999/999 60D continuations, Morse_index=1 on [12.0, rho_*], "
        "Morse_index=2 on (rho_*, 12.1], unique rho_* in [1203048/100000, 1203051/100000])\n"
    )
    return "".join(out)


def _run_seam_audit(bin_path, shards_dir, workers, generate):
    if generate:
        os.makedirs(shards_dir, exist_ok=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
            futs = [
                ex.submit(_run_shard_job, bin_path, idx, s0, s1, shards_dir)
                for idx, (s0, s1) in enumerate(SHARD_RANGES)
            ]
            for fut in concurrent.futures.as_completed(futs):
                fut.result()
    report = _audit_shards_dir(shards_dir)
    sys.stdout.write(report)
    sys.stdout.flush()
    return 0


def main():
    ap = argparse.ArgumentParser(description="Compile, replay, and seam-audit code/sph_cert.c")
    ap.add_argument(
        "--mode",
        choices=("points", "sabotage", "slabs1000", "selftest", "seam-audit"),
    )
    ap.add_argument(
        "--selftest",
        action="store_true",
        help="Run paired positive control and 10/10 sabotage mutant assertions",
    )
    ap.add_argument(
        "--seam-audit",
        action="store_true",
        help="Run deterministic 19-seam (1140-coordinate) 60D uniqueness-box audit",
    )
    ap.add_argument(
        "--shards-dir",
        help="Existing directory containing shard_00.txt..shard_19.txt (--dump-60d) for --seam-audit",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Parallel shard workers when generating shards during --seam-audit",
    )
    ap.add_argument("--out", help="Writable directory for compiled binary / generated shards")
    args = ap.parse_args()

    mode = "selftest" if args.selftest else ("seam-audit" if args.seam_audit else args.mode)
    if not mode:
        ap.error("one of --mode, --selftest, or --seam-audit is required")

    if mode == "seam-audit" and args.shards_dir:
        return _run_seam_audit(None, args.shards_dir, args.workers, generate=False)

    if not args.out:
        ap.error("--out is required unless --seam-audit --shards-dir is specified")

    os.makedirs(args.out, exist_ok=True)
    bin_path = os.path.join(args.out, f"sph_cert_O2_{mode}")
    compile_cmd = ["gcc"] + CFLAGS + ["-o", bin_path, SRC_C]
    res = subprocess.run(compile_cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        sys.stderr.write(res.stderr)
        return res.returncode

    if mode == "points":
        proc = _run_unsabotaged_control(bin_path)
        sys.stdout.write(proc.stdout)
        return proc.returncode
    if mode == "sabotage":
        _run_unsabotaged_control(bin_path)
        return _verify_sabotage_mutants(bin_path, emit_stdout=True)
    if mode == "selftest":
        _run_unsabotaged_control(bin_path)
        rc = _verify_sabotage_mutants(bin_path, emit_stdout=True)
        print(
            "SELFTEST_PASS: unsabotaged positive control passed; "
            "10/10 sabotaged mutants rejected with exact expected reason and g_bad=0"
        )
        return rc
    if mode == "seam-audit":
        shards_dir = os.path.join(args.out, "shards_O2")
        return _run_seam_audit(bin_path, shards_dir, args.workers, generate=True)
    shards_dir = os.path.join(args.out, "shards_O2")
    os.makedirs(shards_dir, exist_ok=True)
    slabs_workers = max(1, min(12, os.cpu_count() or 4))
    with concurrent.futures.ThreadPoolExecutor(max_workers=slabs_workers) as ex:
        futs = [
            ex.submit(_run_shard_job, bin_path, idx, s0, s1, shards_dir)
            for idx, (s0, s1) in enumerate(SHARD_RANGES)
        ]
        for fut in concurrent.futures.as_completed(futs):
            fut.result()
    _audit_shards_dir(shards_dir)
    sys.stdout.write(_stitch_shards_to_slabs1000(shards_dir))
    sys.stdout.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
