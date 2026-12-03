#!/usr/bin/env python3
"""Independent exact coverage and finite-output audit for the CSS certificate.

Standard-library only. Does not import, execute, or trust the deposited coverage
routine or its summary. CSV rational endpoints are parsed with Fraction. Every
floating-point enclosure endpoint is interpreted as its exact binary64 value.
This checks coverage and algebraic consequences of recorded bounds; it does not
replace a fresh evaluation of the interval recurrences or the WKB remainder.
"""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import re
import sys


class AuditFailure(Exception):
    pass


def require(condition, message):
    if not condition:
        raise AuditFailure(message)


def rational(value, context):
    try:
        return F(str(value))
    except (ValueError, ZeroDivisionError) as exc:
        raise AuditFailure(f"Invalid rational {context}: {value!r}") from exc


def binary64(value, context):
    try:
        number = float(value)
    except (ValueError, OverflowError) as exc:
        raise AuditFailure(f"Invalid binary64 {context}: {value!r}") from exc
    require(math.isfinite(number), f"Nonfinite binary64 {context}: {value!r}")
    return F.from_float(number)


def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        require(reader.fieldnames is not None, f"Missing CSV header: {path}")
        rows = list(reader)
    require(rows, f"Empty CSV: {path}")
    require(all(None not in row for row in rows), f"Malformed CSV: {path}")
    return rows


def parameter_pair(row, context):
    pair = (rational(row["p_lo"], context), rational(row["p_hi"], context))
    require(F(1) <= pair[0] < pair[1] <= F(2), f"Invalid p interval {context}: {pair}")
    return pair


def exact_partition(intervals, start, end, context):
    ordered = sorted(intervals)
    require(ordered and ordered[0][0] == start and ordered[-1][1] == end,
            f"Wrong endpoints for {context}")
    require(all(a < b for a, b in ordered), f"Nonproper interval in {context}")
    for left, right in zip(ordered, ordered[1:]):
        require(left[1] == right[0], f"Gap or overlap in {context}: {left}, {right}")
    return ordered


def row_statistics(row, context):
    n = rational(row["N"], context + ":N")
    require(n.denominator == 1 and n > 0, f"Invalid Taylor degree {context}")
    s = binary64(row["S_upper"], context + ":S")
    tail = binary64(row["tail_upper"], context + ":tail")
    m = binary64(row["M_upper"], context + ":M")
    require(s >= 0 and tail >= 0 and m >= 0, f"Negative bound {context}")
    require(n > s, f"N<=S {context}: {n} <= {s}")
    return {"N": n, "S": s, "tail": tail, "M": m, "N_minus_S": n-s}


def name_pair(path):
    match = re.fullmatch(r"p_([0-9.]+)_([0-9.]+)", path.stem)
    require(match is not None, f"Unexpected certificate filename: {path.name}")
    return F(match.group(1)), F(match.group(2))


def expected_threshold(pair):
    for upper, omega in [(F(5, 4), 28), (F(69, 50), 40), (F(37, 25), 42),
                         (F(79, 50), 44), (F(42, 25), 46), (F(7, 4), 48),
                         (F(2), 40)]:
        if pair[0] < upper:
            require(pair[1] <= upper, f"p box crosses WKB threshold: {pair}")
            return F(omega)
    raise AuditFailure(f"No WKB threshold for {pair}")


def display(number):
    return {"binary64_approximation": float(number), "exact_rational": str(number)}


def audit(directory):
    require(directory.is_dir(), f"Missing spectral directory: {directory}")
    proof_files = []

    # A decimal rational interval for sqrt(3), proved here by integer arithmetic.
    scale = 10**60
    lower_integer = math.isqrt(3*scale*scale)
    sqrt3_lo, sqrt3_hi = F(lower_integer, scale), F(lower_integer+1, scale)
    require(sqrt3_lo**2 < 3 < sqrt3_hi**2, "Invalid rational sqrt(3) enclosure")

    low_path = directory / "low.csv"
    proof_files.append(low_path)
    low_rows = csv_rows(low_path)
    require(len(low_rows) == 70, f"Expected 70 low boxes, got {len(low_rows)}")
    low_pairs = []
    low_g, low_tails, low_slack = [], [], []
    for index, row in enumerate(low_rows):
        context = f"low row {index+1}"
        low_pairs.append(parameter_pair(row, context))
        require(rational(row["z_lo"], context) == 0 and
                rational(row["z_hi"], context) == 4, f"Wrong z coverage {context}")
        lo, hi = binary64(row["G_lower"], context), binary64(row["G_upper"], context)
        require(0 < lo <= hi, f"Invalid or nonpositive G interval {context}")
        stats = row_statistics(row, context)
        low_g.append(lo); low_tails.append(stats["tail"]); low_slack.append(stats["N_minus_S"])
    require(len(set(low_pairs)) == len(low_pairs), "Repeated low p box")
    exact_partition(low_pairs, F(1), F(2), "low p coverage")

    # Read each direct file independently, without using direct_all.csv for proof.
    direct_paths = sorted((directory/"direct").glob("*.csv"))
    require(len(direct_paths) == 125, f"Expected 125 direct files, got {len(direct_paths)}")
    direct_groups, direct_f1, direct_tails, direct_slack = {}, [], [], []
    direct_counter = Counter()
    direct_fields = ("p_lo", "p_hi", "omega_lo", "omega_hi", "F1_lower",
                     "F1_upper", "tail_upper", "M_upper", "S_upper", "N")
    rectangle_count = 0
    for path in direct_paths:
        proof_files.append(path)
        rows = csv_rows(path)
        pair = parameter_pair(rows[0], path.name)
        require(pair == name_pair(path), f"Filename/p mismatch in {path.name}")
        require(pair not in direct_groups, f"Duplicate direct group: {pair}")
        frequencies, local_f1 = [], []
        for index, row in enumerate(rows):
            context = f"{path.name}:{index+2}"
            require(parameter_pair(row, context) == pair, f"Mixed p boxes {context}")
            olo, ohi = rational(row["omega_lo"], context), rational(row["omega_hi"], context)
            require(2 <= olo < ohi, f"Invalid frequency interval {context}")
            frequencies.append((olo, ohi))
            lo, hi = binary64(row["F1_lower"], context), binary64(row["F1_upper"], context)
            require(0 < lo <= hi, f"Invalid/nonpositive F1 interval {context}")
            stats = row_statistics(row, context)
            direct_f1.append(lo); local_f1.append(lo)
            direct_tails.append(stats["tail"]); direct_slack.append(stats["N_minus_S"])
            direct_counter[tuple(row[field] for field in direct_fields)] += 1
        end = max(interval[1] for interval in frequencies)
        exact_partition(frequencies, F(2), end, f"frequency coverage for {pair}")
        rectangle_count += len(rows)
        direct_groups[pair] = {"omega_end": end, "rectangles": len(rows),
                               "F1_min": min(local_f1)}
    exact_partition(direct_groups, F(1), F(2), "direct p coverage")
    require(rectangle_count == 46185, f"Expected 46185 direct rectangles, got {rectangle_count}")

    # Redundancy check only: the deposited aggregate must equal the direct files.
    aggregate_path = directory / "direct_all.csv"
    aggregate_rows = csv_rows(aggregate_path)
    aggregate_counter = Counter(tuple(row[field] for field in direct_fields) for row in aggregate_rows)
    require(aggregate_counter == direct_counter, "direct_all.csv differs from individual direct files")
    del aggregate_counter, aggregate_rows, direct_counter

    high_paths = sorted((directory/"high").glob("*.json"))
    require(len(high_paths) == 125, f"Expected 125 WKB files, got {len(high_paths)}")
    high_pairs, high_b, high_match, high_rhs, high_logder = [], [], [], [], []
    high_tails, high_s, high_slack, independent_rhs, independent_logder = [], [], [], [], []
    overlaps, ledger = [], []
    remainder_cells = 0
    for path in high_paths:
        proof_files.append(path)
        record = json.loads(path.read_text())
        pair = parameter_pair(record, path.name)
        require(pair == name_pair(path), f"Filename/p mismatch in {path.name}")
        require(pair not in high_pairs, f"Duplicate WKB group: {pair}")
        high_pairs.append(pair)
        require(pair in direct_groups, f"WKB box has no corresponding direct group: {pair}")
        omega = rational(record["omega_min"], path.name)
        require(omega == expected_threshold(pair), f"Wrong WKB threshold {path.name}")
        require(rational(record["T"], path.name) == 7, f"Unexpected matching T {path.name}")
        require(rational(record["N"], path.name) == 180, f"Unexpected WKB N {path.name}")
        overlap = direct_groups[pair]["omega_end"]-omega
        require(overlap >= 0, f"Frequency gap before WKB region {pair}")
        overlaps.append(overlap)
        stats = row_statistics(record, path.name)
        high_tails.append(stats["tail"]); high_s.append(stats["S"]); high_slack.append(stats["N_minus_S"])

        radius = rational(record["cone_R"], path.name)
        require(radius == F(49, 100) and 0 < radius < F(1, 2), f"Invalid cone radius {path.name}")
        match = binary64(record["matching_ratio_upper"], path.name)
        zp = binary64(record["zplus_lower"], path.name)
        bound = binary64(record["b_upper"], path.name)
        rhs_recorded = binary64(record["cone_rhs_upper"], path.name)
        log_recorded = binary64(record["logder_lower"], path.name)
        require(0 <= match < radius and zp > 0 and bound >= 0,
                f"Invalid matching or remainder data {path.name}")
        require(record["pass_certificate"] is True, f"WKB producer reported failure {path.name}")

        # Re-evaluate cone and logarithmic derivative with exact rational arithmetic.
        rhs_upper = -sqrt3_lo*radius/2 + bound*(1+radius)*(2+radius)/3
        log_lower = sqrt3_lo*(F(1, 2)-radius)/(1+radius)**2
        require(rhs_upper < 0 and log_lower > 0, f"Independent cone inequality fails {path.name}")
        require(rhs_recorded >= rhs_upper and rhs_recorded < 0,
                f"Recorded cone upper bound is not conservative {path.name}")
        require(0 < log_recorded <= log_lower,
                f"Recorded logarithmic derivative lower bound is not conservative {path.name}")
        independent_rhs.append(rhs_upper); independent_logder.append(log_lower)
        high_b.append(bound); high_match.append(match); high_rhs.append(rhs_recorded); high_logder.append(log_recorded)

        # Uniform matching enclosures include t=0 and all t<=T/omega_min.
        for name, denominator in (("sinc_enclosure", 6), ("cos_enclosure", 2)):
            enclosure = record[name]
            require(isinstance(enclosure, list) and len(enclosure) == 2,
                    f"Malformed {name} {path.name}")
            lo, hi = (binary64(value, path.name+":"+name) for value in enclosure)
            exact_polynomial_lower = 1-F(7)**2/(denominator*omega**2)
            require(0 < lo <= exact_polynomial_lower <= 1 <= hi,
                    f"Nonuniform matching {name} {path.name}")

        remainder_path = path.with_name(path.stem+"_remainder.csv")
        proof_files.append(remainder_path)
        cells = csv_rows(remainder_path)
        require(len(cells) == 2048, f"Expected 2048 remainder cells {path.name}")
        cell_bounds, intervals = [], []
        for index, cell in enumerate(cells):
            context = f"{remainder_path.name}:{index+2}"
            lo, hi = rational(cell["w_lo"], context), rational(cell["w_hi"], context)
            require((lo, hi) == (F(index, 2048), F(index+1, 2048)),
                    f"Wrong exact remainder subdivision {context}")
            intervals.append((lo, hi))
            bcell = binary64(cell["b_upper"], context)
            require(0 <= bcell <= bound, f"Remainder cell exceeds global bound {context}")
            cell_bounds.append(bcell)
        exact_partition(intervals, F(0), F(1), f"WKB remainder w coverage {pair}")
        require(max(cell_bounds) == bound, f"Global b bound is not the recorded cell maximum {path.name}")
        remainder_cells += len(cells)
        ledger.append({"p_lo": str(pair[0]), "p_hi": str(pair[1]),
                       "omega_direct_end": str(direct_groups[pair]["omega_end"]),
                       "omega_WKB_start": str(omega), "overlap": str(overlap),
                       "direct_rectangles": direct_groups[pair]["rectangles"],
                       "b_upper": float(bound), "matching_ratio_upper": float(match),
                       "independent_cone_rhs_upper": float(rhs_upper)})
    require(set(high_pairs) == set(direct_groups), "WKB/direct p partitions differ")
    exact_partition(high_pairs, F(1), F(2), "WKB p coverage")

    extrema = {
        "G_min": min(low_g), "F1_min": min(direct_f1),
        "low_tail_max": max(low_tails), "direct_tail_max": max(direct_tails),
        "high_tail_max": max(high_tails), "high_S_max": max(high_s),
        "high_matching_ratio_max": max(high_match), "high_b_max": max(high_b),
        "high_recorded_cone_rhs_max": max(high_rhs),
        "high_independent_cone_rhs_max": max(independent_rhs),
        "high_recorded_logder_min": min(high_logder),
        "high_independent_logder_min": min(independent_logder),
        "low_N_minus_S_min": min(low_slack), "direct_N_minus_S_min": min(direct_slack),
        "high_N_minus_S_min": min(high_slack), "direct_WKB_overlap_min": min(overlaps),
    }
    quoted = {
        "G_gt_0.034749": extrema["G_min"] > F("0.034749"),
        "F1_gt_0.30529": extrema["F1_min"] > F("0.30529"),
        "logder_gt_0.0078016": extrema["high_recorded_logder_min"] > F("0.0078016"),
        "matching_lt_0.329865": extrema["high_matching_ratio_max"] < F("0.329865"),
        "b_lt_0.336132": extrema["high_b_max"] < F("0.336132"),
        "cone_rhs_lt_minus_0.0086586": extrema["high_recorded_cone_rhs_max"] < -F("0.0086586"),
        "high_S_lt_69.626_lt_180": extrema["high_S_max"] < F("69.626") < F(180),
        "high_tail_lt_4.215e-53": extrema["high_tail_max"] < F("4.215e-53"),
        "low_tail_lt_7.103956e-10": extrema["low_tail_max"] < F("7.103956e-10"),
        "direct_tail_lt_4.044052e-4": extrema["direct_tail_max"] < F("4.044052e-4"),
    }
    require(all(quoted.values()), f"A quoted manuscript bound fails: {quoted}")
    digests = []
    for path in sorted(proof_files):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        digests.append(f"{path.relative_to(directory)}\0{digest}\n")
    return {
        "all_pass": True,
        "method": "independent standard-library CSV/JSON audit; exact rational mesh; exact binary64 endpoint values",
        "scope": "coverage, finite positivity/tail prerequisites and independent exact cone algebra; not an independent recomputation of recurrence/remainder enclosures",
        "spectral_directory": str(directory.resolve()),
        "counts": {"low_boxes": len(low_rows), "direct_p_boxes": len(direct_groups),
                   "direct_rectangles": rectangle_count, "high_boxes": len(high_pairs),
                   "remainder_cells": remainder_cells, "proof_files": len(proof_files)},
        "exact_coverage": {"low_p": "[1,2]", "low_z_every_box": "[0,4]",
                           "direct_p": "[1,2]", "direct_omega_start_every_box": "2",
                           "direct_WKB_overlap_every_box": True,
                           "WKB_remainder_every_box": "[0,1], exact 1/2048 subdivision"},
        "aggregate_direct_csv_matches": True,
        "sqrt3_rational_enclosure": [str(sqrt3_lo), str(sqrt3_hi)],
        "sqrt3_enclosure_proved_by_integer_squares": True,
        "extrema": {name: display(value) for name, value in extrema.items()},
        "quoted_bounds_pass": quoted,
        "proof_files_sha256_digest": hashlib.sha256("".join(digests).encode()).hexdigest(),
        "per_parameter_box": ledger,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spectral_directory", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    try:
        result = audit(args.spectral_directory)
        status = 0
    except (AuditFailure, KeyError, OSError, json.JSONDecodeError) as exc:
        result = {"all_pass": False, "spectral_directory": str(args.spectral_directory),
                  "error": str(exc)}
        status = 1
    output = json.dumps(result, indent=2)+"\n"
    if args.out:
        args.out.write_text(output)
    print(json.dumps({key: value for key, value in result.items()
                      if key not in ("per_parameter_box", "sqrt3_rational_enclosure")}, indent=2))
    return status


if __name__ == "__main__":
    sys.exit(main())
