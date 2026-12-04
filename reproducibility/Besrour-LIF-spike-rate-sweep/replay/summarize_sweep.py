"""Replay complete ngspice cases and print both precision versions of the sweep."""

import argparse
import csv
import hashlib
import math
from numbers import Integral, Real
from pathlib import Path

from run_sweep import CURRENTS, ROOT, case_dir, check_inputs, read_case
from score_sweep import score_trace


OUTPUTS = ROOT.parent
SCORER_SHA256 = "478cf47f99714e74f342f0c866413a455af3e055922a7d9513594d40eaa6b30c"
EVENT_FIELDS = (
    "receiver", "input_nA", "t_stop_ns", "index", "launch_ns", "outcome",
    "response_ns", "lag_ps", "width_ps", "rearm_ns",
)
# Column labels in the text view are intentionally shorter than the CSV field names.
DISPLAY = [
    ("Receiver events and rates (GHz)", [
        ("N_launches", "Launch"), ("N_accepted", "Accept"), ("N_raw", "Raw"),
        ("f_accepted_GHz", "f_accepted"), ("f_raw_GHz", "f_raw"), ("f_launch_GHz", "f_launch"),
        ("contract_status", "Event contract"), ("nominal_screen_pass", "Nominal pass")]),
    ("Fixed-window counts divided by observation time (GHz)", [
        ("launch_count_rate_GHz", "Launch/window"), ("accepted_count_rate_GHz", "Accept/window"),
        ("raw_count_rate_GHz", "Raw/window")]),
    ("Accepted-cycle signed rail energy (fJ/cycle)", [
        ("N_cycle_intervals", "Intervals"), ("E_cycle_tx_fJ", "TX"), ("E_cycle_rx_fJ", "RX"),
        ("E_cycle_load_fJ", "Load"), ("E_cycle_total_fJ", "Total")]),
    ("Fixed-window signed rail energy (fJ/accept)", [
        ("N_accepted", "Accepts"), ("E_fixed_tx_fJ", "TX"), ("E_fixed_rx_fJ", "RX"),
        ("E_fixed_load_fJ", "Load"), ("E_fixed_total_fJ", "Total")]),
    ("Average RX power and analytical AC idle-bias reference", [
        ("P_rx_uW", "P_RX (uW)"), ("P_bias_uW", "AC P_bias (uW)"),
        ("bias_per_accept_fJ", "P_bias/f_accepted (fJ)")]),
    ("Scorer exceptions (counts)", [
        ("N_missed", "Missed"), ("N_ambiguous", "Ambiguous"),
        ("N_unresolved_launch", "Unresolved TX"), ("N_unresolved_output", "Unresolved RX"),
        ("N_unmatched_qualified", "Unmatched RX"), ("N_unmatched_excursions", "Excursions")]),
    ("Trace completion and actual windows (ns)", [
        ("t_stop_ns", "Requested"), ("t_final_ns", "Final sample"), ("samples", "Rows"),
        ("log_complete", "Log complete"), ("timestep_too_small", "Step abort"),
        ("window_start_ns", "Window start"), ("window_end_ns", "Window end"),
        ("cycle_start_ns", "First launch"), ("cycle_end_ns", "Last launch")]),
]


def format_value(value, three_sf=False):
    if value is None:
        return ""
    if isinstance(value, Integral):
        return str(int(value))
    if isinstance(value, Real):
        number = float(value)
        if not math.isfinite(number):
            raise ValueError(f"Unexpected nonfinite result: {number}")
        return format(number, "#.3g") if three_sf else repr(number)
    return str(value)


def load_score(receiver, current, stop_ns, bias):
    directory = case_dir(receiver, current, stop_ns)
    # read_case checks simulator log and row count, monotonicity, final timestamp
    # and SHA-256 hashes before exposing a waveform.
    metadata, samples = read_case(directory)
    if (metadata["receiver"], metadata["input_nA"], metadata["t_stop_ns"]) != (receiver, current, stop_ns):
        raise ValueError(f"Case identity differs from requested settings: {directory}")
    label = {"ac": "AC", "static": "static"}[receiver]
    row, events = score_trace(samples, receiver=label, input_nA=current,
                              t_stop_s=stop_ns*1e-9, bias_uW=bias)
    row["log_complete"] = int(metadata["normal_completion"])
    row["timestep_too_small"] = int(metadata["timestep_too_small"])
    row["observed_max_step_ps"] = metadata["max_step_ps"]
    row["run"] = directory.relative_to(ROOT).as_posix()
    event_rows = [dict(receiver=label, input_nA=current, t_stop_ns=stop_ns, **event)
                  for event in events]
    if len(event_rows) != row["N_launches"] or sum(e["outcome"] == "accepted" for e in events) != row["N_accepted"]:
        raise ValueError(f"Event identities disagree with summary for {directory}")
    return row, event_rows


def replay(currents, stop_ns, bias_stop_ns):
    check_inputs(require_models=False)
    if hashlib.sha256((ROOT / "scorer.py").read_bytes()).hexdigest() != SCORER_SHA256:
        raise ValueError("Manuscript scorer checksum mismatch")
    baseline, _ = load_score("ac", 0, bias_stop_ns, None)
    if baseline["N_launches"] or baseline["N_raw"]:
        raise ValueError("Unexpected TX launch or physical RX pulse in the AC zero-input control")
    bias = baseline["P_rx_uW"]
    rows, event_rows = [], []
    for current in currents:
        for receiver in ("ac", "static"):
            row, events = load_score(receiver, current, stop_ns, bias)
            rows.append(row)
            event_rows.extend(events)
    return rows, event_rows


def write_csv(path, rows, fields, three_sf=False):
    with path.open("w", encoding="utf-8", newline="") as dest:
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            writer.writerow([format_value(row.get(key), three_sf) for key in fields])


def render_text(rows):
    blocks = [
        "Besrour LIF current sweep",
        "The event contract uses the original 0–100 ps, 80%, 4 ps and 20% RX rules. "
        "Nominal pass also requires ≥8 accepted launches and 0.45–0.85 GHz.",
        "Interval rates need ≥2 crossings. Raw RX pulses meet width and rearm independently of launch pairing. "
        "A dash denotes an undefined metric. Zero counts are shown explicitly.",
        "The analytical reference uses the AC zero-stimulus RX-rail power at each row's own accepted rate.",
    ]
    for compact, precision in ((False, "Full precision (round-trip binary64)"),
                               (True, "Manuscript precision (three significant figures)")):
        blocks.append("\n" + precision)
        for title, columns in DISPLAY:
            headers = ["Link", "I (nA)"] + [label for _, label in columns]
            # Input currents identify the cases; retain their exact labels in both views.
            body = [[row["receiver"], f'{row["input_nA"]:g}'] +
                    [format_value(row[key], compact) or "—" for key, _ in columns] for row in rows]
            widths = [max(len(v) for v in column) for column in zip(headers, *body)]
            lines = ["  ".join(text.rjust(width) for text, width in zip(line, widths))
                     for line in [headers, *body]]
            blocks.extend([title, "\n".join(lines)])
    return "\n\n".join(blocks) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--currents", nargs="+", type=float, default=CURRENTS)
    parser.add_argument("--stop-ns", type=float, default=25)
    parser.add_argument("--bias-stop-ns", type=float, default=25,
                        help="Stop time of the zero-input AC control used in the reference")
    parser.add_argument("--prefix", default="sweep", help="Output stem under outputs/")
    args = parser.parse_args()
    if Path(args.prefix).name != args.prefix:
        parser.error("The output prefix must be a filename stem.")
    if any(not math.isfinite(i) or i < 0 for i in args.currents):
        parser.error("Currents must be finite and nonnegative.")
    currents = sorted(set(args.currents), reverse=True)
    if args.prefix == "sweep" and (set(currents) != set(CURRENTS) or args.stop_ns != 25 or args.bias_stop_ns != 25):
        parser.error("Use a distinct output prefix for a sensitivity run.")
    rows, events = replay(currents, args.stop_ns, args.bias_stop_ns)
    fields = list(rows[0])
    for suffix, compact in (("full", False), ("3sf", True)):
        write_csv(OUTPUTS / f"{args.prefix}_{suffix}.csv", rows, fields, compact)
    write_csv(OUTPUTS / f"{args.prefix}_events.csv", events, EVENT_FIELDS)
    result = render_text(rows)
    (OUTPUTS / f"{args.prefix}_tables.txt").write_text(result, encoding="utf-8")
    print(result, end="")


if __name__ == "__main__":
    main()
