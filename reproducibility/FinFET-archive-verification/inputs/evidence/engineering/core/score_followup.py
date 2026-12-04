#!/usr/bin/env python3
"""Score the frozen grid, deadline sensitivity, and signed crossing times."""
import argparse
from dataclasses import dataclass
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path
import sys
import zlib

import numpy as np

from run_followup import GRID, HERE

LEFT = 5e-9
ORIGINAL = (80, 4, 20, 100)
TARGET = 0.646


def load_case(folder):
    meta = json.loads((folder / 'case.json').read_text())
    if (folder / 'trace.npz').exists():
        with np.load(folder / 'trace.npz', allow_pickle=False) as src:
            data = src['samples']
    else:
        fmt = json.loads((folder / 'trace.format.json').read_text())
        rows, cols = fmt['shape']
        packed = zlib.decompress((folder / 'trace.xor').read_bytes())
        bits = np.frombuffer(packed, 'u1').reshape(cols * 8, rows).T.copy().view('<u8')
        np.bitwise_xor.accumulate(bits, axis=0, out=bits)
        data = bits.view('<f8')
        if hashlib.sha256(data.tobytes()).hexdigest() != fmt['sha256_raw_f64le']:
            raise ValueError(f'Waveform checksum mismatch: {folder}')
    if (not np.isfinite(data).all() or not np.all(np.diff(data[:, 0]) > 0)
            or not np.isclose(data[-1, 0], meta['duration_ns'] * 1e-9, rtol=1e-8, atol=0)
            or 'aborted' in (folder / 'spice.log').read_text().lower()):
        raise ValueError(f'Incomplete or invalid waveform: {folder}')
    return Waveform(meta, data)


def GHz(times):
    return 1e-9 / np.mean(np.diff(times)) if len(times) > 1 else None


def complete(pulse):
    return np.isfinite(pulse.width) and np.isfinite(pulse.rearmed)


def pulse_rate(events, right, width):
    rises = [p.rise for p in events if LEFT <= p.rise < right and complete(p) and p.width >= width * 1e-12]
    return len(rises), GHz(rises)


@dataclass
class Score:
    pairs: dict
    qualified: list
    unmatched: int
    excursions: int
    events: list


def pair(source, outputs, right, stop, width, deadline):
    width *= 1e-12
    deadline *= 1e-12
    used, pairs, qualified, events = set(), {}, [], []
    # Score all launches in order. The first in-window launch may follow a carry-in.
    for i, launch in enumerate(source):
        start = launch.rise
        if start >= right:
            break
        nxt = source[i + 1].rise if i + 1 < len(source) else stop
        eligible = LEFT <= start
        hits, pending = [], []
        for j, out in enumerate(outputs):
            if j in used or not start <= out.rise <= min(start + deadline, nxt):
                continue
            if complete(out) and out.width >= width and out.rearmed <= nxt:
                hits.append(j)
            elif (not complete(out) and nxt == stop and out.width >= width):
                pending.append(j)
        if eligible and not complete(launch):
            outcome = 'unresolved_launch'
        elif start + deadline > stop or pending:
            outcome = 'unresolved_output'
        elif len(hits) > 1:
            outcome = 'ambiguous'
        elif len(hits) == 1:
            j = hits[0]
            used.add(j)
            pairs[i] = outputs[j]
            outcome = 'accepted'
        else:
            outcome = 'missed'
        if eligible:
            if complete(launch):
                qualified.append(i)
            event = dict(index=i, launch_ns=start * 1e9, outcome=outcome)
            if outcome == 'accepted':
                event.update(response_ns=pairs[i].rise * 1e9,
                             lag_ps=(pairs[i].rise - start) * 1e12,
                             width_ps=pairs[i].width * 1e12,
                             rearm_ns=pairs[i].rearmed * 1e9)
            events.append(event)
    leftover = [p for j, p in enumerate(outputs) if j not in used and LEFT <= p.rise < right]
    unmatched = sum(complete(p) and p.width >= width for p in leftover)
    return Score(pairs, qualified, unmatched, len(leftover) - unmatched, events)


class Waveform:
    def __init__(self, meta, data):
        self.meta = meta
        self.data = data
        self.time = data[:, 0]
        self.rail = meta['volts']
        self.tx_rail = meta.get('txrail') or self.rail
        self.stop = self.time[-1]
        self.cache = {}

    def pulses(self, node, threshold):
        key = (node, threshold)
        if key not in self.cache:
            t, tx, rx, _, sink = self.data[:, :5].T
            controls = {'tx': (tx, self.tx_rail, .05, True),
                        'rx': (rx, self.rail, .20, False),
                        'sink': (self.rail - sink, self.rail, .20, False)}
            signal, rail, low, armed = controls[node]
            self.cache[key] = analyze.pulses(t, signal, threshold * rail / 100, low * rail, armed)
        return self.cache[key]

    def score(self, settings, guard_ps, energy=False):
        high, width, launch_high, deadline = settings
        right = self.stop - guard_ps * 1e-12
        source = self.pulses('tx', launch_high)
        rx = self.pulses('rx', high)
        sink = self.pulses('sink', 80)
        a = pair(source, rx, right, self.stop, width, deadline)
        b = pair(source, sink, right, self.stop, width, deadline)
        accepted = [a.pairs[i] for i in a.qualified if i in a.pairs]
        starts = [source[i].rise for i in a.qualified]
        counts = {k: sum(e['outcome'] == k for e in a.events)
                  for k in ('accepted', 'missed', 'ambiguous', 'unresolved_launch', 'unresolved_output')}
        count_rx, rate_rx = pulse_rate(rx, right, width)
        accepted_rate = GHz([p.rise for p in accepted])
        lags = [(a.pairs[i].rise - source[i].rise) * 1e12 for i in a.qualified if i in a.pairs]
        row = dict(case=self.meta['name'], link=self.meta['link'], rx_threshold_pct=high,
                   width_min_ps=width, launch_threshold_pct=launch_high, deadline_ps=deadline,
                   window_start_ns=5, window_end_ns=right * 1e9, launches=len(a.events), **counts,
                   unmatched_qualified=a.unmatched, unmatched_unqualified=a.excursions,
                   rxout_pulses=count_rx, rxout_pulse_rate_GHz=rate_rx,
                   launch_rate_GHz=GHz(starts), accepted_rate_GHz=accepted_rate,
                   accepted_count_per_window_GHz=len(accepted) / ((right - LEFT) * 1e9),
                   min_latency_ps=min(lags) if lags else None, max_latency_ps=max(lags) if lags else None,
                   inverter_transitions_given_rx_accept=sum(i in b.pairs for i in a.qualified if i in a.pairs),
                   all_launches_accepted=bool(a.events and len(accepted) == len(a.events)),
                   passes_link=bool(len(accepted) >= 8 and len(accepted) == len(a.events)
                                    and not (a.unmatched or a.excursions) and accepted_rate is not None
                                    and .45 <= accepted_rate <= .85))
        if energy:
            result = self.energies(starts, right, row)
            row.update(result)
        return row, a.events

    def energies(self, starts, right, row):
        powers = -self.data[:, 5:8] * [self.tx_rail, self.rail, self.rail]
        total = powers.sum(axis=1)
        full = None
        if (len(starts) > 1 and row['all_launches_accepted']
                and not (row['unmatched_qualified'] or row['unmatched_unqualified'])):
            full = analyze.area(self.time, total, starts[0], starts[-1]) * 1e15 / (len(starts) - 1)
        energy = analyze.area(self.time, total, LEFT, right) * 1e15
        return dict(system_fJ_accepted_cycle=full, window_total_fJ=energy,
                    window_fJ_per_accept=energy / row['accepted'] if row['accepted'] else None)

    def isolated(self):
        pulses = [p.rise for p in self.pulses('tx', 20)
                  if LEFT <= p.rise < self.stop - 250e-12 and complete(p)]
        energy = analyze.area(self.time, -self.tx_rail * self.data[:, 5], pulses[0], pulses[-1])
        return dict(case=self.meta['name'], launch_count=len(pulses), cycle_count=len(pulses) - 1,
                    launch_rate_GHz=GHz(pulses), isolated_fJ_cycle=energy * 1e15 / (len(pulses) - 1))


def select(archive):
    rows = []
    for cap in GRID:
        wave = load_case(HERE / 'runs' / f'lif_grid_{cap}')
        count, rate = pulse_rate(wave.pulses('rx', 80), wave.stop - 250e-12, 4)
        rows.append(dict(capacitance_fF=cap, rxout_pulses=count, rxout_pulse_rate_GHz=rate,
                         signed_mismatch_GHz=rate - TARGET if rate is not None else None,
                         relative_mismatch_pct=(rate / TARGET - 1) * 100 if rate is not None else None))
    rankable = [row for row in rows if row['signed_mismatch_GHz'] is not None]
    choice = min(rankable, key=lambda row: abs(row['signed_mismatch_GHz']))
    ref = load_case(archive / 'results/lif_pair_normal_rx_0.15625')
    count, rate = pulse_rate(ref.pulses('rx', 80), ref.stop - 250e-12, 4)
    choice = {**choice, 'target_GHz': TARGET, 'reference_rxout_pulses': count,
              'reference_rxout_pulse_rate_GHz': rate}
    (HERE / 'selection.json').write_text(json.dumps(choice, indent=2) + '\n')
    verify.save(HERE / 'grid_rate_selection.csv', rows)
    print(choice, flush=True)


def lif_results(archive):
    cap = json.loads((HERE / 'selection.json').read_text())['capacitance_fF']
    roots = [(archive / 'results', 'lif_pair_normal_rx_0.15625'),
             (archive / 'results', 'lif_pair_low_rx_0.15625')]
    roots += [(HERE / 'runs', n) for n in ('lif_reference_replay', f'lif_grid_{cap}', f'lif_selected_{cap}_rx_fine')]
    original, deadlines, events, edge_checks, iso = [], [], [], [], []
    for root, name in roots:
        wave = load_case(root / name)
        original.append(wave.score(ORIGINAL, 250, energy=True)[0])
        for deadline in (100, 150, 200, 300):
            settings = (*ORIGINAL[:3], deadline)
            edge_checks.append(wave.score(settings, 300, energy=True)[0])
            row, outcomes = wave.score(settings, 1000, energy=True)
            deadlines.append(row)
            events.extend(dict(case=name, deadline_ps=deadline, **event) for event in outcomes)
    for root, name in [(archive / 'results', f'lif_pair_{rail}_none_0.15625') for rail in ('normal', 'low')] + [
            (HERE / 'runs', f'lif_selected_{cap}_isolated{suffix}') for suffix in ('', '_fine')]:
        iso.append(load_case(root / name).isolated())
    verify.save(HERE / 'selected_original_contract.csv', original)
    verify.save(HERE / 'deadline_rescore.csv', deadlines)
    verify.save(HERE / 'deadline_events.csv', events)
    verify.save(HERE / 'deadline_edge_check_24p7ns.csv', edge_checks)
    verify.save(HERE / 'isolated_energy.csv', iso)


def sensitivity(archive):
    full, summary, single = [], [], []
    choices = [path for path in sorted((archive / 'results').iterdir()) if path.is_dir()]
    choices += sorted(path for path in (HERE / 'runs').iterdir() if path.is_dir())
    for path in choices:
        meta = json.loads((path / 'case.json').read_text())
        if meta['link'] not in ('rx', 'static'):
            continue
        wave = load_case(path)
        baseline = wave.score(ORIGINAL, 1000)[0]
        rows = []
        for setting in product((70, 80, 90), (2, 4, 8), (10, 20, 30), (100, 150, 200, 300)):
            row = wave.score(setting, 1000)[0]
            for field in ('all_launches_accepted', 'passes_link'):
                row[field + '_flipped'] = row[field] != baseline[field]
            row['inverter_count_changed'] = (
                row['inverter_transitions_given_rx_accept'] != baseline['inverter_transitions_given_rx_accept'])
            rows.append(row)
            if sum(a != b for a, b in zip(setting, ORIGINAL)) <= 1:
                single.append(row)
        full.extend(rows)
        summary.append(dict(case=path.name, baseline_accepts=baseline['accepted'],
                            baseline_launches=baseline['launches'], baseline_passes_link=baseline['passes_link'],
                            min_accepts=min(r['accepted'] for r in rows), max_accepts=max(r['accepted'] for r in rows),
                            acceptance_flips=sum(r['all_launches_accepted_flipped'] for r in rows),
                            full_link_flips=sum(r['passes_link_flipped'] for r in rows),
                            inverter_count_changes=sum(r['inverter_count_changed'] for r in rows),
                            settings_with_unresolved=sum(r['unresolved_launch'] + r['unresolved_output'] > 0 for r in rows)))
    verify.save(HERE / 'scoring_sensitivity.csv', full)
    verify.save(HERE / 'scoring_sensitivity_summary.csv', summary)
    verify.save(HERE / 'scoring_one_factor.csv', single)


def crossing_brackets(t, signal, level):
    indices = np.flatnonzero((signal[:-1] < level) & (signal[1:] >= level))
    rises = analyze.edges(t, signal, level)
    return {rise: (t[i], t[i + 1]) for rise, i in zip(rises, indices)}


def timing(archive):
    roots = [(archive / 'results', n) for n in ('ah_thermal_60', 'ah_thermal_85', 'ah_hot_fine')]
    roots += [(HERE / 'runs', p.name) for p in sorted((HERE / 'runs').glob('ah_*'))]
    rows, details, contract = [], [], []
    for root, name in roots:
        wave = load_case(root / name)
        for setting in ((70, 4, 20, 100), (80, 4, 10, 100), ORIGINAL):
            contract.append(wave.score(setting, 250)[0])
        t, tx, rx, _, sink = wave.data[:, :5].T
        right = wave.stop - 250e-12
        for pct in (20, 50):
            raw_tx = crossing_brackets(t, tx, pct * wave.tx_rail / 100)
            launches = wave.pulses('tx', pct)
            for node, voltage in [('rx', rx), ('sink', wave.rail - sink)]:
                raw_out = crossing_brackets(t, voltage, 80 * wave.rail / 100)
                outputs = wave.pulses(node, 80)
                paired = []
                for i, launch in enumerate(launches):
                    if not (LEFT <= launch.rise < right and complete(launch)):
                        continue
                    nxt = launches[i + 1].rise if i + 1 < len(launches) else t[-1]
                    near = [p for p in outputs if abs(p.rise - launch.rise) <= 100e-12
                            and complete(p) and p.width >= 4e-12 and p.rearmed <= nxt]
                    if len(near) != 1:
                        continue
                    pulse = near[0]
                    ol, oh = raw_out[pulse.rise]
                    tl, th = raw_tx[launch.rise]
                    paired.append(dict(case=name, node=node, launch_pct=pct, launch_ns=launch.rise * 1e9,
                                       signed_lag_ps=(pulse.rise - launch.rise) * 1e12,
                                       bracket_low_ps=(ol - th) * 1e12, bracket_high_ps=(oh - tl) * 1e12,
                                       launch_bracket_ps=(th - tl) * 1e12, output_bracket_ps=(oh - ol) * 1e12))
                details.extend(paired)
                row = dict(case=name, temperature_C=wave.meta['temp_C'], method=wave.meta['method'],
                           max_step_setting_ps=wave.meta['step_ps'], observed_max_step_ps=np.diff(t).max() * 1e12,
                           launch_pct=pct, node=node, pairs=len(paired), crosses_launch_level=bool(raw_tx),
                           launch_crossings_in_window=sum(LEFT <= s < right for s in raw_tx),
                           steady_tx_peak_V=tx[(t >= LEFT) & (t < right)].max())
                if paired:
                    row.update(min_lag_ps=min(p['signed_lag_ps'] for p in paired),
                               max_lag_ps=max(p['signed_lag_ps'] for p in paired),
                               min_bracket_ps=min(p['bracket_low_ps'] for p in paired),
                               max_bracket_ps=max(p['bracket_high_ps'] for p in paired),
                               max_interpolant_to_bracket_bound_ps=max(
                                   max(p['signed_lag_ps'] - p['bracket_low_ps'],
                                       p['bracket_high_ps'] - p['signed_lag_ps']) for p in paired))
                rows.append(row)
    verify.save(HERE / 'thermal_timing.csv', rows)
    verify.save(HERE / 'thermal_crossings.csv', details)
    verify.save(HERE / 'thermal_contract_scoring.csv', contract)


def historical(phase1):
    spec = importlib.util.spec_from_file_location('phase1_analyze', phase1 / 'analyze.py')
    original = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    public = original.audit_public()
    (HERE / 'historical_public_row.json').write_text(json.dumps(public, indent=2) + '\n')
    runs = phase1 / 'results/runs111'
    rows = [original.analyze_run(runs / name, 'runs111') for name in ('target_legacy', 'tight_0p15625ps')]
    verify.save(HERE / 'historical_rescore.csv', rows)


def main():
    global analyze, verify
    parser = argparse.ArgumentParser()
    parser.add_argument('archive', type=Path)
    parser.add_argument('phase', choices=['select', 'lif', 'sensitivity', 'timing', 'historical'])
    parser.add_argument('--phase1', type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.archive.resolve()))
    import analyze
    import verify
    phase = {'select': select, 'lif': lif_results, 'sensitivity': sensitivity, 'timing': timing}
    if args.phase == 'historical':
        historical(args.phase1.resolve())
    else:
        phase[args.phase](args.archive)


if __name__ == '__main__':
    main()
