#!/usr/bin/env python3
"""Independent energy audit for a thermal-replay bundle with the shared loop.

Reads the CSV reports produced by thermal-replay and checks, without using the
C++ solver or ledger code:

  * every fluid-segment balance closes (inventory change = solid exchange
    + advection in - advection out);
  * every per-phase whole-system balance closes (solid + fluid inventory
    change = generation + external boundary + net flow energy in);
  * solid-liquid exchange booked on a fluid patch cancels the fluid gain, so
    internal transfer is never counted as an external loss;
  * loop flow rows are consistent with their direction and the system totals.

Usage: check_loop_report.py BUNDLE_DIR
Exits non-zero with a message on the first failed audit.
"""

import csv
import sys
from pathlib import Path


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def close(actual, expected, scale):
    tolerance = 1e-8 * max(abs(actual), abs(expected), scale, 1.0) + 1e-6
    return abs(actual - expected) <= tolerance


def main(bundle):
    bundle = Path(bundle)
    fluids = read_csv(bundle / "fluids.csv")
    flows = read_csv(bundle / "flows.csv")
    system = read_csv(bundle / "system.csv")
    patches = read_csv(bundle / "patches.csv")

    errors = []
    checked = 0

    # 1. Per-fluid balances and patch cancellation.
    patch_incoming = {}
    for row in patches:
        key = (row["phase"], row["patch"])
        patch_incoming[key] = patch_incoming.get(key, 0.0) + float(row["incoming_J"])

    for row in fluids:
        start = float(row["start_inventory_J"])
        end = float(row["end_inventory_J"])
        sx = float(row["solid_exchange_in_J"])
        fin = float(row["advection_in_J"])
        fout = float(row["advection_out_J"])
        reported = float(row["balance_error_J"])
        residual = (end - start) - sx - fin + fout
        scale = abs(start) + abs(end) + abs(sx) + abs(fin) + abs(fout)
        checked += 1
        if not close(residual, 0.0, scale):
            errors.append(
                f"fluid {row['phase']}/{row['fluid']} balance residual {residual:.6g} "
                f"(reported {reported:.6g})"
            )
        patch_energy = patch_incoming.get((row["phase"], row["patch"]), 0.0)
        if not close(patch_energy + sx, 0.0, abs(patch_energy) + abs(sx)):
            errors.append(
                f"internal exchange does not cancel for {row['phase']}/{row['patch']}: "
                f"patch={patch_energy:.6g} fluid={sx:.6g}"
            )

    # 2. Per-loop flow semantics and aggregation into the system table.
    flow_by_phase = {}
    for row in flows:
        q = float(row["flow_m3_s"])
        direction = row["direction"]
        fin = float(row["flow_in_J"])
        fout = float(row["flow_out_J"])
        net = float(row["net_flow_in_J"])
        checked += 1
        if direction == "stopped":
            if q != 0.0 or fin != 0.0 or fout != 0.0 or row["outlet_K"] != "":
                errors.append(f"stopped loop row {row['phase']}/{row['loop']} has flow energy")
        elif direction == "forward" and not q > 0.0:
            errors.append(f"forward row {row['phase']}/{row['loop']} has non-positive q")
        elif direction == "reverse" and not q < 0.0:
            errors.append(f"reverse row {row['phase']}/{row['loop']} has non-negative q")
        if not close(net, fin - fout, abs(fin) + abs(fout)):
            errors.append(f"flow net mismatch for {row['phase']}/{row['loop']}")
        entry = flow_by_phase.setdefault(row["phase"], [0.0, 0.0])
        entry[0] += fin
        entry[1] += fout

    # 3. Whole-system closure.
    for row in system:
        solid_delta = float(row["solid_end_J"]) - float(row["solid_start_J"])
        fluid_delta = float(row["fluid_end_J"]) - float(row["fluid_start_J"])
        generated = float(row["generated_J"])
        external = float(row["external_boundary_in_J"])
        fin = float(row["flow_in_J"])
        fout = float(row["flow_out_J"])
        reported = float(row["balance_error_J"])
        residual = (solid_delta + fluid_delta) - generated - external - (fin - fout)
        scale = (abs(solid_delta) + abs(fluid_delta) + abs(generated)
                 + abs(external) + abs(fin) + abs(fout))
        checked += 1
        if not close(residual, 0.0, scale):
            errors.append(
                f"system {row['phase']} closure residual {residual:.6g} "
                f"(reported {reported:.6g})"
            )
        aggregated = flow_by_phase.get(row["phase"], [0.0, 0.0])
        if not close(fin, aggregated[0], abs(fin) + aggregated[0]):
            errors.append(f"system {row['phase']} flow-in disagrees with flows.csv")
        if not close(fout, aggregated[1], abs(fout) + aggregated[1]):
            errors.append(f"system {row['phase']} flow-out disagrees with flows.csv")
        sx_memo = float(row["solid_fluid_exchange_into_fluid_J"])
        fluid_sx = sum(
            float(r["solid_exchange_in_J"]) for r in fluids if r["phase"] == row["phase"]
        )
        if not close(sx_memo, fluid_sx, abs(sx_memo) + abs(fluid_sx)):
            errors.append(f"system {row['phase']} internal exchange memo disagrees with fluids.csv")

    if errors:
        for error in errors:
            print(f"AUDIT FAIL: {error}", file=sys.stderr)
        print(f"loop report audit failed: {len(errors)} problem(s) across {checked} checks")
        return 1
    print(f"loop report audit OK: {checked} checks closed in {bundle}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: check_loop_report.py BUNDLE_DIR", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1]))
