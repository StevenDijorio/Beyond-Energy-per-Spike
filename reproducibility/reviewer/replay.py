"""Recompute the two manuscript rows from saved or newly generated samples."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import sys
import zlib

import numpy as np

from scorer import area, GHz, LEFT, pair, pulses

ROOT = Path(__file__).resolve().parent


def read_text_trace(path, columns):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as source:
        header = source.readline().lower().split()
        if header != [col.lower() for col in columns]:
            raise ValueError(f"Unexpected column order in {path}: {header}")
        return np.loadtxt(source, ndmin=2)


def read_lif_trace(folder, override):
    fmt = json.loads((folder / "trace.format.json").read_text())
    if override is not None:
        return read_text_trace(override, fmt["columns"])
    rows, cols = fmt["shape"]
    packed = zlib.decompress((folder / "trace.xor").read_bytes())
    bits = np.frombuffer(packed, "u1").reshape(cols * 8, rows).T.copy().view("<u8")
    np.bitwise_xor.accumulate(bits, axis=0, out=bits)
    data = bits.view("<f8")
    if hashlib.sha256(data.tobytes()).hexdigest() != fmt["sha256_raw_f64le"]:
        raise ValueError("Decoded waveform checksum failed")
    return data


def validate(data, columns, stop_ns):
    if (len(data) < 2 or data.shape[1] != columns or not np.isfinite(data).all()
            or not (np.diff(data[:, 0]) > 0).all()
            or not np.isclose(data[-1, 0] * 1e9, stop_ns, rtol=1e-8, atol=0)):
        raise ValueError(f"Invalid or incomplete transient (expected {stop_ns:g} ns)")


def crossing(t, signal, index, threshold):
    if index == 0:
        return t[0]
    fraction = (threshold - signal[index-1]) / (signal[index] - signal[index-1])
    return t[index-1] + fraction * (t[index] - t[index-1])


def table4(folder, override):
    data = read_text_trace(override or folder / "trace.txt.gz",
                           ["time", "v(net1)", "v(net2)", "v(net3)", "v(vdd!)", "i(vvdd)"])
    validate(data, 6, 20)
    t, _, _, signal, rail, current = data.T
    power = -rail * current
    dt = np.diff(t)
    high, low = .20 * rail[0], .05 * rail[0]
    # One pass defines both the sample-index gates and their continuous boundaries.
    start = None
    starts = 0
    gates = []
    for i, value in enumerate(signal[:-1]):
        if start is None and value > high:
            starts += 1
            start = i
        if start is not None and value < low:
            gates.append((start, i))
            start = None
    if not gates:
        raise ValueError("No complete pulse gates")
    fixed = rectangle = clipped_trapezoid = full_cell_trapezoid = 0.0
    settled_rises = []
    for first, last in gates:
        # The historical sum includes both sample indices, even the closing sample.
        indices = slice(first, last + 1)
        next_indices = slice(first + 1, last + 2)
        fixed += power[indices].sum() * dt[0]
        rectangle += np.dot(power[indices], dt[indices])
        full_cell_trapezoid += np.dot((power[indices] + power[next_indices]) / 2, dt[indices])
        rise = crossing(t, signal, first, high)
        end = crossing(t, signal, last, low)
        clipped_trapezoid += area(t, power, rise, end)
        if rise >= LEFT:
            settled_rises.append(rise)
    settled_intervals = len(settled_rises) - 1
    settled_energy = None
    if settled_intervals > 0:
        settled_energy = area(t, power, settled_rises[0], settled_rises[-1]) * 1e15 / settled_intervals
    scale = 1e18 / starts
    public = np.loadtxt(folder / "archived_sweep.txt", skiprows=1)
    selected = public[(public[:, 0] == .61) & (public[:, 1] == .125e-15)]
    if len(selected) != 1:
        raise ValueError("Expected one matching historical sweep row")
    print(f"Coarse reconstructed AH waveform: {len(t)} samples, {starts} detected pulses, "
          f"{len(gates)} completed gates.")
    print(f"First and largest sample intervals: {dt[0]*1e12:.4f} and {dt.max()*1e12:.4f} ps.")
    print(f"All {len(gates)} gates have a sample after their closing index; "
          f"highest index last+1 = {gates[-1][1]+1} of {len(t)-1} (zero-based).")
    return dict(
        starts=starts, completed=len(gates), fixed=fixed*scale, rectangle=rectangle*scale,
        clipped_trapezoid=clipped_trapezoid*scale, full_cell_trapezoid=full_cell_trapezoid*scale,
        ratio=clipped_trapezoid/fixed, settled_intervals=max(0, settled_intervals),
        settled_energy=settled_energy, archived=selected[0, 4]*1e18,
    )


def table1(folder, override):
    data = read_lif_trace(folder, override)
    meta = json.loads((folder / "case.json").read_text())
    validate(data, 9, meta["duration_ns"])
    t, tx, rx = data[:, :3].T
    rail = meta["volts"]
    txrail = meta.get("txrail") or rail
    launches = pulses(t, tx, .20*txrail, .05*txrail, True)
    outputs = pulses(t, rx, .80*rail, .20*rail, False)
    right = t[-1] - 250e-12
    pairing = pair(launches, outputs, right, t[-1], width=4, deadline=100)
    indices = [i for i in pairing.qualified if i in pairing.pairs]
    count = len(indices)
    rate = GHz([pairing.pairs[i].rise for i in indices])
    power = -data[:, 5:8] * [txrail, rail, rail]
    fixed_work = sum(area(t, watts, LEFT, right) for watts in power.T) * 1e15
    result = dict(accepted=count, intervals=None, rate=rate, cycle=None,
                  fixed=fixed_work/count if count else None)
    print(f"Fixed window: {LEFT*1e9:.2f} to {right*1e9:.2f} ns; "
          f"{fixed_work:.9f} fJ / {count} receiver accepts.")
    if (count >= 2 and count == len(pairing.events)
            and not (pairing.unmatched or pairing.excursions)):
        left_cycle = launches[indices[0]].rise
        right_cycle = launches[indices[-1]].rise
        intervals = count - 1
        works = [area(t, watts, left_cycle, right_cycle)*1e15 for watts in power.T]
        result.update(intervals=intervals, cycle=sum(works)/intervals)
        print(f"First to last accepted launch: {left_cycle*1e9:.12f} to {right_cycle*1e9:.12f} ns.")
        for name, work in zip(("Transmitter", "Receiver", "Load"), works):
            print(f"  {name:12s} {work:.9f} fJ / {intervals} intervals = {work/intervals:.9f} fJ/cycle")
        print(f"  Total        {sum(works):.9f} fJ / {intervals} complete intervals.")
    return result


def print_checks(rows, observed, show_three_figures=False):
    if show_three_figures:
        print(f"  {'Value':>6}  {'Units':10} {'Recorded value':>20} {'Check reference':>16}  Check  Quantity")
    else:
        print(f"\n{'Quantity':37} {'Reference':>11} {'Observed':>16}  {'Unit':18} Match")
    passed = True
    for key, label, reference, unit in rows:
        decimals = len(reference.partition(".")[2])
        value = observed[key]
        valid = value is not None and np.isfinite(value)
        match = valid and f"{value:.{decimals}f}" == reference
        status = "PASS" if match else "FAIL"
        if show_three_figures:
            display = f"{value:.3g}" if valid else "undefined"
            record = repr(float(value)) if valid and decimals else str(value)
            print(f"  {display:>6}  {unit:10} {record:>20} {reference:>16}  {status:5}  {label}")
        else:
            display = f"{value:.{max(decimals, 7)}f}" if valid and decimals else str(value)
            print(f"{label:37} {reference:>11} {display:>16}  {unit:18} {status}")
        passed = passed and match
    return passed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("table4", "table1"))
    parser.add_argument("--trace", type=Path, help="use this ngspice wrdata file in place of the saved trace")
    args = parser.parse_args()
    folder = ROOT / "data" / args.case
    compute = table4 if args.case == "table4" else table1
    observed = compute(folder, args.trace)
    # Read independent reference numbers only after all observations have been calculated.
    expected = json.loads((ROOT / "expected.json").read_text())[args.case]
    if args.case == "table4":
        passed = True
        for group, rows in expected.items():
            print(f"\n{group}")
            passed = print_checks(rows, observed, show_three_figures=True) and passed
        print("\nThe clipped-to-fixed ratio combines changes in interval weighting, quadrature and "
              "endpoint treatment on this reconstruction.")
        print("The earlier public row is a lookup. Its original raw waveform was unavailable.")
    else:
        passed = print_checks(expected, observed)
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
