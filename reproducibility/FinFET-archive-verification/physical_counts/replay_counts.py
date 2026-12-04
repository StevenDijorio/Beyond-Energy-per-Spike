"""Replay the manuscript's seven Table 2 traces and the two 60 °C scoring windows."""
import argparse
import csv
import hashlib
import importlib
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import numpy as np


INPUTS = Path(__file__).resolve().parents[1] / 'inputs'
ARCHIVE_SHA256 = '241c9342b278d053c8c5391b1f21b156728ac7471c0f74c2601a98d705cb80ec'
PHASE = 'evidence/phase3/REPRODUCTION_PACKAGE'
FOLLOWUP = 'evidence/followup'
CASES = {
    'ah_finest': 'Nominal 27 °C',
    'ah_thermal_60': '60 °C',
    'ah_thermal_85': '85 °C',
    'ah_v067': '0.67 V common',
    'ah_0.68_rx': '0.68 V TX, 0.61 V RX and load',
    'ah_wire': '0.25 fF wire',
    'ah_alt': 'Alternate model and solver',
}
BASELINE = 'evidence/engineering/tables/table2_archived_rescore.csv'
THERMAL = FOLLOWUP + '/thermal_contract_scoring.csv'
SHORTER = FOLLOWUP + '/scoring_one_factor.csv'


SCORER_FILES = (PHASE + '/analyze.py', PHASE + '/run.py',
                FOLLOWUP + '/score_followup.py', FOLLOWUP + '/run_followup.py')
TRACE_FILES = ('case.json', 'case.cir', 'trace.xor', 'trace.format.json', 'spice.log')


def load_scorer(directory):
    sys.path[:0] = [str(directory/PHASE), str(directory/FOLLOWUP)]
    score = importlib.import_module('score_followup')
    score.analyze = importlib.import_module('analyze')
    return score


def trace(directory, score, case):
    folder = directory / PHASE / 'results' / case
    wave = score.load_case(folder)  # SHA-256 of decoded binary64, finite values, chronological samples, stop.
    fmt = json.loads((folder/'trace.format.json').read_text())
    if fmt['columns'][:5] != ['time', 'v(tx)', 'v(rxout)', 'v(mem)', 'v(sinkout)']:
        raise ValueError(f'{case}: unexpected measurement columns')
    log = (folder/'spice.log').read_text().lower()
    if re.search(r'timestep too small|aborted|fatal error',log):
        raise ValueError(f'{case}: transient aborted')
    if (f'no. of data rows : {len(wave.time)}' not in log
            or not re.search(r'ngspice-(?:44\.2|47) done',log)
            or not np.isclose(wave.stop,25e-9,rtol=8*np.finfo(float).eps,atol=0)):
        raise ValueError(f'{case}: trace completion mismatch')
    return wave, fmt['sha256_raw_f64le']


def physical_lags(score, source, outputs, right, stop):
    # Diagnostic signed alignment only. The canonical one-sided timing score is computed separately.
    lags = []
    for i, launch in enumerate(source):
        if not (score.LEFT <= launch.rise < right and score.complete(launch)):
            continue
        nxt = source[i+1].rise if i+1 < len(source) else stop
        matches = [p for p in outputs if abs(p.rise - launch.rise) <= 100e-12
                   and score.complete(p) and p.width >= 4e-12 and p.rearmed <= nxt]
        if len(matches) != 1:
            raise ValueError('Expected exactly one physical output within ±100 ps of each launch')
        lags.append((matches[0].rise-launch.rise)*1e12)
    return lags


def replay(score, wave, digest, high, guard, citation, reference):
    scored, _ = wave.score((high,4,20,100),guard)
    for field in ('launches','accepted','inverter_transitions_given_rx_accept','rxout_pulses',
                  'missed','unmatched_qualified','unmatched_unqualified'):
        if scored[field] != int(reference[field]):
            raise ValueError(f'{wave.meta["name"]}: archived {field} differs from replay')
    right = wave.stop-guard*1e-12
    tx = wave.pulses('tx',20)
    rx = wave.pulses('rx',high)
    load = wave.pulses('sink',80)   # scorer transforms to VDD - V(sinkout)
    physical_load, _ = score.pulse_rate(load,right,4)
    rx_lags = physical_lags(score,tx,rx,right,wave.stop)
    load_lags = physical_lags(score,tx,load,right,wave.stop)
    load_score = score.pair(tx,load,right,wave.stop,4,100)
    load_inside = sum(i in load_score.pairs for i in load_score.qualified)
    accepted = scored['accepted']
    load_given = scored['inverter_transitions_given_rx_accept']
    if (len(load_lags) != physical_load or len(rx_lags) != scored['rxout_pulses']
            or sum(t>=0 for t in rx_lags) != accepted or sum(t>=0 for t in load_lags) != load_inside):
        raise ValueError(f'{wave.meta["name"]}: signed-lag cross-check failed')
    return dict(
        evidence=citation,case=wave.meta['name'],condition=CASES[wave.meta['name']],
        tmax_ps=wave.meta['step_ps'],analysis_start_ns=5,analysis_end_ns=25-guard/1e3,
        tx_threshold_pct=20,rx_threshold_pct=high,load_threshold_pct=80,
        launches=scored['launches'],raw_physical_rx=scored['rxout_pulses'],
        rx_accepted=accepted,raw_physical_load=physical_load,
        load_in_timing_window_all_launches=load_inside,
        load_in_timing_window_given_rx_accept=load_given,load_denominator=accepted,
        conditional_load_fraction=f'{load_given}/{accepted}' if accepted else 'undefined',
        rx_early=sum(t<0 for t in rx_lags),rx_lag_min_ps=min(rx_lags),rx_lag_max_ps=max(rx_lags),
        load_early=sum(t<0 for t in load_lags),load_lag_min_ps=min(load_lags),load_lag_max_ps=max(load_lags),
        raw_physical_rx_entire_saved_trace=sum(score.complete(p) and p.width >= 4e-12 for p in rx),
        saved_rows=len(wave.time),last_timestamp_s=wave.stop,decoded_sha256=digest,
    )


def archived_ref(directory, filename):
    with (directory/filename).open(newline='') as source:
        return {(r['case'],int(r['rx_threshold_pct'])):r for r in csv.DictReader(source)
                if (r['width_min_ps'],r['launch_threshold_pct'],r['deadline_ps']) == ('4','20','100')}


def score_inputs(directory):
    rows = []
    score = load_scorer(directory)
    refs = {name:archived_ref(directory,name) for name in (BASELINE,THERMAL,SHORTER)}
    for case in CASES:
        wave, digest = trace(directory,score,case)
        rows.append(replay(score,wave,digest,80,250,'Table 2',refs[BASELINE][case,80]))
        if case == 'ah_thermal_60':
            threshold_rows = [(70,250,'Section 4.2',THERMAL),(80,1000,'Supplement S2',SHORTER),
                              (70,1000,'Supplement S2',SHORTER)]
            for high,guard,label,source in threshold_rows:
                rows.append(replay(score,wave,digest,high,guard,label,refs[source][case,high]))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='Original full FinFET revision context ZIP')
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('event_counts.csv'))
    args = parser.parse_args()
    if args.archive:
        with args.archive.open('rb') as file:
            if hashlib.file_digest(file,'sha256').hexdigest() != ARCHIVE_SHA256:
                raise ValueError('Revision archive SHA-256 mismatch')
        with ZipFile(args.archive) as archive, TemporaryDirectory() as tmp:
            members = list(SCORER_FILES) + [BASELINE, THERMAL, SHORTER]
            members.extend(f'{PHASE}/results/{case}/{name}' for case in CASES for name in TRACE_FILES)
            archive.extractall(tmp, members)
            rows = score_inputs(Path(tmp))
    else:
        rows = score_inputs(INPUTS)
    with args.output.open('w',newline='') as file:
        writer = csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    for r in rows:
        print(f"{r['evidence']:<13} {r['case']:<15} {r['rx_threshold_pct']}% RX "
              f"raw={r['raw_physical_rx']} accepted={r['rx_accepted']}/{r['launches']} "
              f"load raw={r['raw_physical_load']} conditional={r['conditional_load_fraction']}")


if __name__ == '__main__':
    main()
