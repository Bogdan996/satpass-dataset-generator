"""Validate generator output (parquet chunks).

Usage:
    python -m satpass_gen.validate_output [OUTPUT_DIR]

OUTPUT_DIR defaults to ``outputs``. Exit code 0 means all checks passed.
Checks: column names/order, int64 keys, finite non-fit values, unit-circle
sin/cos pairs, 60 rows per pass (``--n-obs``), constant forward targets
inside each pass. ``fit_*`` columns may be all-NaN when track compression
is disabled; mixed finite/NaN in a fit column is reported as a problem.
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pyarrow.parquet as pq

from .build_rows import COLUMN_NAMES, FORWARD_GROUPS

_FWD_COLS = [c for _, _, cols in FORWARD_GROUPS for c in cols]
_FIT_PREFIX = "fit_"


def _col(table, name: str) -> np.ndarray:
    return table.column(name).to_numpy(zero_copy_only=False)


def validate_file(path: str, n_obs: int) -> list[str]:
    problems: list[str] = []
    table = pq.read_table(path)

    if table.column_names != list(COLUMN_NAMES):
        # Допускаются только дополнительные fit-окна после базовых fit_* колонок.
        base = list(COLUMN_NAMES)
        got = table.column_names
        if got[: len(base)] != base:
            problems.append(
                f"{path}: column mismatch (expected {len(base)} base columns, "
                f"got {len(got)}); first={got[:3]}"
            )
            return problems

    for key in ("tle_index", "pass_index"):
        if str(table.schema.field(key).type) != "int64":
            problems.append(f"{path}: {key} dtype is {table.schema.field(key).type}, expected int64")

    n_rows = table.num_rows
    if n_rows == 0:
        problems.append(f"{path}: empty file")
        return problems

    # --- конечность значений (fit_* могут быть целиком NaN) ---
    for name in table.column_names:
        if name in ("tle_index", "pass_index"):
            continue
        arr = np.asarray(_col(table, name), dtype=np.float64)
        finite = np.isfinite(arr)
        if name.startswith(_FIT_PREFIX):
            if not (finite.all() or not finite.any()):
                problems.append(f"{path}: fit column {name} mixes finite and NaN values")
        elif not finite.all():
            problems.append(f"{path}: column {name} has {int((~finite).sum())} non-finite values")

    # --- sin^2 + cos^2 ≈ 1 ---
    for sin_name, cos_name in (("sin_Az", "cos_Az"), ("sin_El", "cos_El")):
        s = np.asarray(_col(table, sin_name), dtype=np.float64)
        c = np.asarray(_col(table, cos_name), dtype=np.float64)
        v = s * s + c * c
        if not (v.max() < 1 + 1e-10 and v.min() > 1 - 1e-10):
            problems.append(f"{path}: {sin_name}^2+{cos_name}^2 out of [1-1e-10, 1+1e-10]")

    # --- группы проходов: размер и константность forward-таргетов ---
    tle = np.asarray(_col(table, "tle_index"))
    pas = np.asarray(_col(table, "pass_index"))
    keys = tle.astype(np.int64) * 1000003 + pas.astype(np.int64)
    order = np.argsort(keys, kind="stable")
    sorted_keys = keys[order]
    bounds = np.flatnonzero(
        np.concatenate(([True], sorted_keys[1:] != sorted_keys[:-1], [True]))
    )
    for gi in range(len(bounds) - 1):
        idx = order[bounds[gi] : bounds[gi + 1]]
        if len(idx) != n_obs:
            problems.append(
                f"{path}: pass tle={tle[idx[0]]} pass={pas[idx[0]]} "
                f"has {len(idx)} rows, expected {n_obs}"
            )
            continue
        for col in _FWD_COLS:
            vals = np.asarray(_col(table, col), dtype=np.float64)[idx]
            if np.unique(vals).size > 1:
                problems.append(f"{path}: forward column {col} is not constant inside a pass")
                break

    print(f"{path}: {n_rows} rows, {len(bounds) - 1} passes")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Validate satpass-gen parquet output")
    ap.add_argument("output_dir", nargs="?", default="outputs",
                    help="directory with sat_passes_chunk_*.parquet (default: outputs)")
    ap.add_argument("--n-obs", type=int, default=60,
                    help="expected rows per pass (default: 60)")
    args = ap.parse_args(argv)

    pattern = os.path.join(args.output_dir, "sat_passes_chunk_*.parquet")
    files = sorted(glob.glob(pattern))
    print(f"Found {len(files)} chunk files in {args.output_dir}")
    if not files:
        print("NO OUTPUT FILES!")
        return 1

    problems: list[str] = []
    for path in files:
        problems.extend(validate_file(path, args.n_obs))

    if problems:
        print(f"\n{len(problems)} PROBLEM(S):")
        for p in problems[:50]:
            print(f"  - {p}")
        if len(problems) > 50:
            print(f"  ... and {len(problems) - 50} more")
        print("\nCHECKS FAILED")
        return 1

    print("\nALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
