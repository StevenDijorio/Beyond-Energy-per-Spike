"""Print the three primary-tuning rows for the higher-resistance AC receiver."""
import argparse
import json
from pathlib import Path

from replay import ROOT, read_lif_trace, validate
from scorer import area, GHz, LEFT, pair, pulses


def metrics(folder, trace=None):
    meta = json.loads((folder / "case.json").read_text())
    data = read_lif_trace(folder, trace)
    validate(data, 9, meta["duration_ns"])
    t, tx, rx = data[:, :3].T
    rail = meta["volts"]
    right = t[-1] - 250e-12
    source = pulses(t, tx, .20 * rail, .05 * rail, True)
    responses = pulses(t, rx, .80 * rail, .20 * rail, False)
    scoring = pair(source, responses, right, t[-1], 4, 100)
    indices = [i for i in scoring.qualified if i in scoring.pairs]
    rate = GHz([scoring.pairs[i].rise for i in indices])
    powers = -rail * data[:, 5:8]
    rx_power = area(t, powers[:, 1], LEFT, right) / (right - LEFT) * 1e6
    clean = (len(indices) >= 2 and len(indices) == len(scoring.events)
             and not (scoring.unmatched or scoring.excursions))
    energy = None
    if clean:
        start, stop = source[indices[0]].rise, source[indices[-1]].rise
        energy = sum(area(t, p, start, stop) for p in powers.T) * 1e15 / (len(indices) - 1)
    return len(indices), len(scoring.events), rate, rx_power, energy


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=("ah_2meg", "lif_2meg", "base_2meg"))
    parser.add_argument("--trace", type=Path)
    args = parser.parse_args()
    if args.trace and not args.case:
        parser.error("--trace requires --case")
    expected = json.loads((ROOT / "data/table3/expected.json").read_text())
    passed = True
    for name in ([args.case] if args.case else expected):
        accepts, launches, rate, rx_power, energy = metrics(ROOT / "data/table3" / name, args.trace)
        fields = [f"{accepts}/{launches}", f"{rate:.4f}" if rate is not None else "undefined",
                  f"{rx_power:.3f}", f"{energy:.3f}" if energy is not None else "undefined"]
        print(f"{name}: accepts/launches, accepted rate (GHz), receiver power (uW), linked energy (fJ/cycle)")
        print("  manuscript: " + "  |  ".join(expected[name]))
        print("  observed:   " + "  |  ".join(fields))
        match = fields == expected[name]
        print("  " + ("PASS" if match else "FAIL"))
        passed = passed and match
    raise SystemExit(0 if passed else 1)
