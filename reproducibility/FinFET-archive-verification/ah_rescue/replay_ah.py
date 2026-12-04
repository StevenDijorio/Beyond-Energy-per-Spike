"""Verify saved AH waveforms with the archived scorer and export the S4 metrics.

Run with Python 3.11+ and NumPy. Pass the extracted engineering and phase-3
archive roots if the defaults do not match your local directory layout.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np


CASES = (
    ('ah_static', 'P1/N3', 'primary default'),
    ('ah_static_direct_3', 'P1/N3', 'screen control'),
    ('ah_static_direct_12', 'P1/N12', 'screen'),
    ('ah_static_direct_24', 'P1/N24', 'screen'),
    ('ah_static_direct_48', 'P1/N48', 'screen'),
    ('ah_static_selected_fine', 'P1/N48', 'fine confirmation'),
    ('ah_finest', 'AC 1 MΩ', 'primary AC reference'),
)
CONTRACT = (80, 4, 20, 100)
EVENT_KEYS = ('launches', 'accepted', 'missed', 'ambiguous', 'unresolved_launch', 'unresolved_output',
              'unmatched_qualified', 'unmatched_unqualified', 'inverter_transitions_given_rx_accept',
              'rxout_pulses', 'rxout_pulse_rate_GHz', 'launch_rate_GHz', 'accepted_rate_GHz',
              'min_latency_ps', 'max_latency_ps', 'all_launches_accepted', 'passes_link')


def table(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(observed, expected):
    if expected in ('', None):
        return observed is None
    if isinstance(observed, (bool, np.bool_)):
        return str(bool(observed)) == str(expected)
    return observed is not None and math.isclose(float(observed), float(expected),
                                                  rel_tol=5e-13, abs_tol=1e-15)


def export(path, rows, compact=False):
    def fmt(value):
        if isinstance(value, (float, np.floating)):
            return format(value, '#.3g') if compact else repr(float(value))
        return value
    with path.open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({key: fmt(value) for key, value in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--engineering', type=Path, default=Path(__file__).resolve().parents[1]/'inputs/evidence/engineering')
    parser.add_argument('--phase3', type=Path, default=Path(__file__).resolve().parents[1]/'inputs/evidence/phase3/REPRODUCTION_PACKAGE')
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    engineering = args.engineering.resolve()
    phase3 = args.phase3.resolve()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(engineering))
    # Import the authors' scorer and SHA-256-checked XOR decoder without running simulations.
    import summarize as archived
    final_table = engineering/'tables/receivers_final.csv'
    eng_refs = {r['name']: r for r in table(final_table)}
    figure_refs = {r['case']: r for r in table(engineering/'tables/figure3_rail_breakdown.csv')}
    rows, provenance = [], []
    for name, receiver, role in CASES:
        original = name in ('ah_static', 'ah_finest')
        folder = (phase3/'results' if original else engineering/'runs')/name
        meta = json.loads((folder/'case.json').read_text())
        fmt_file = folder/('trace.format.json' if original else 'trace.json')
        fmt = json.loads(fmt_file.read_text())
        guard_ps = 250 if original else 1000
        if original:
            wave = archived.score.load_case(folder)
            data = wave.data
            summary = json.loads((folder/'metrics.json').read_text())
        else:
            _, data = archived.case_data(folder)
            wave = archived.score.Waveform(meta, data[:, :9])
            status = json.loads((folder/'status.json').read_text())
            assert status['complete'] and status['returncode'] == 0
        log = (folder/'spice.log').read_text().lower()
        logged_rows = re.findall(r'no\. of data rows\s*:\s*(\d+)', log)
        assert logged_rows == [str(len(data))]
        assert 'ngspice-44.2 done' in log and not re.search(r'timestep too small|aborted|fatal error', log)
        t = data[:,0]
        assert list(data.shape) == fmt['shape'] and np.isfinite(data).all() and (np.diff(t) > 0).all()
        assert math.isclose(t[-1], 25e-9, rel_tol=1e-14)
        digest = hashlib.sha256(np.ascontiguousarray(data, dtype='<f8').tobytes()).hexdigest()
        assert digest == fmt.get('sha256', fmt.get('sha256_raw_f64le'))
        result, _ = wave.score(CONTRACT, guard_ps, energy=True)
        left, right = 5e-9, wave.stop-guard_ps*1e-12
        rails = -data[:, 5:8]*[.61, .61, .61]
        fixed = archived.rail_energy(t, rails, left, right)
        n = result['accepted']
        starts = [p.rise for p in wave.pulses('tx',20)
                  if left <= p.rise < right and archived.score.complete(p)]
        cycles = len(starts)-1
        cycle = archived.rail_energy(t, rails, starts[0], starts[-1])/cycles
        clean = bool(n and n == result['launches'] and not any(result[k] for k in
                     ('unmatched_qualified', 'unmatched_unqualified', 'ambiguous', 'unresolved_launch', 'unresolved_output')))
        out = dict(case=name, role=role, receiver=receiver, max_step_ps=meta['step_ps'],
                   guard_ps=guard_ps, window_start_ns=5, window_end_ns=25-guard_ps/1000,
                   samples=len(t), **{key:result[key] for key in EVENT_KEYS}, clean=clean,
                   accepted_cycle_intervals=cycles if clean else 0,
                   rx_peak_V=float(data[(t>=left)&(t<right),2].max()),
                   cycle_system_fJ=result['system_fJ_accepted_cycle'],
                   cycle_tx_fJ=float(cycle[0]) if clean else None,
                   cycle_rx_fJ=float(cycle[1]) if clean else None,
                   cycle_sink_fJ=float(cycle[2]) if clean else None,
                   window_fJ_per_accept=result['window_fJ_per_accept'],
                   window_total_fJ=float(fixed.sum()), window_tx_fJ=float(fixed[0]),
                   window_rx_fJ=float(fixed[1]), window_sink_fJ=float(fixed[2]))
        if original:
            reference = {k:summary[key] for k,key in {
                'launches':'launch_count', 'accepted':'accepted', 'missed':'missed',
                'accepted_rate_GHz':'accepted_rate_GHz','launch_rate_GHz':'launch_rate_GHz',
                'rx_peak_V':'rx_peak_V','max_latency_ps':'latency_max_ps',
                'cycle_system_fJ':'system_full_fJ_accepted_cycle',
                'window_fJ_per_accept':'system_fJ_per_accepted','window_tx_fJ':'tx_energy_fJ_window',
                'window_rx_fJ':'rx_energy_fJ_window','window_sink_fJ':'sink_energy_fJ_window'}.items()}
            for k in ('cycle_tx_fJ','cycle_rx_fJ','cycle_sink_fJ'):
                reference[k] = figure_refs[name].get(k, '')
            metric_source = folder/'metrics.json'
        else:
            reference = {k:eng_refs[name][k] for k in (*EVENT_KEYS,'clean','rx_peak_V',
                         'cycle_system_fJ','cycle_tx_fJ','cycle_rx_fJ','cycle_sink_fJ',
                         'window_fJ_per_accept','window_total_fJ','window_tx_fJ','window_rx_fJ','window_sink_fJ')}
            metric_source = final_table
        for key, expected in reference.items():
            if not check(out[key], expected):
                raise ValueError(f'{name}, {key}: replay={out[key]}, archive={expected}')
            # Preserve the original archived decimal for full-precision export.
            if isinstance(out[key],(float,np.floating)):
                out[key] = float(expected)
        rows.append(out)
        provenance.append(dict(case=name, case_directory=str(Path('evidence/phase3/REPRODUCTION_PACKAGE' if original else 'evidence/engineering') / folder.relative_to(phase3 if original else engineering)), deck_sha256=sha(folder/'case.cir'),
                               packed_trace_sha256=sha(folder/'trace.xor'), decoded_binary64_sha256=digest,
                               log_sha256=sha(folder/'spice.log'), table_source=str(Path('evidence/phase3/REPRODUCTION_PACKAGE' if original else 'evidence/engineering') / metric_source.relative_to(phase3 if original else engineering)),
                               table_sha256=sha(metric_source), source_fields_checked=len(reference),
                               final_time_s=float(t[-1]), logged_samples=len(t)))
        print(f"{name:<25} {n:>2}/{out['launches']:<2}  {out['accepted_rate_GHz']} GHz  "
              f"{out['cycle_system_fJ']} fJ/cycle")
    export(args.output/'ah_full.csv', rows)
    export(args.output/'ah_3sf.csv', rows, compact=True)
    (args.output/'provenance.json').write_text(json.dumps(provenance,indent=2)+'\n')


if __name__ == '__main__':
    main()
