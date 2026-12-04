#!/usr/bin/env python3
"""Analyze adaptive-grid transients using an explicit single-hop event contract."""
from argparse import ArgumentParser
import csv
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np

from run import FIXTURES


@dataclass
class Pulse:
    rise: float
    width: float
    rearmed: float
    peak: float
    peak_time: float


def edges(t, v, level, falling=False):
    if falling:
        indices = np.flatnonzero((v[:-1] > level) & (v[1:] <= level))
    else:
        indices = np.flatnonzero((v[:-1] < level) & (v[1:] >= level))
    fraction = (level-v[indices])/(v[indices+1]-v[indices])
    return t[indices]+fraction*(t[indices+1]-t[indices])


def pulses(t, v, high, low, require_armed):
    up = edges(t, v, high)
    down = edges(t, v, high, falling=True)
    reset = edges(t, v, low, falling=True)
    if v[0] <= low:
        reset = np.r_[t[0], reset]
    events = []
    last_rise = -np.inf
    for rise in up:
        rearm_after = np.searchsorted(reset, rise, side='right')
        if require_armed and (not rearm_after or reset[rearm_after-1] <= last_rise):
            continue
        rearmed = reset[rearm_after] if rearm_after < len(reset) else np.inf
        down_index = np.searchsorted(down, rise, side='right')
        falling = down[down_index] if down_index < len(down) else np.inf
        high_samples = np.flatnonzero((t >= rise) & (t <= falling))
        if not len(high_samples):
            continue
        peak_index = high_samples[np.argmax(v[high_samples])]
        events.append(Pulse(rise, falling-rise, rearmed, v[peak_index], t[peak_index]))
        last_rise = rise
    return events


def area(t, signal, left, right):
    """Piecewise-linear integration with fractional intervals at both endpoints."""
    if left < t[0] or right > t[-1] or left >= right:
        raise ValueError((left, right, t[0], t[-1]))
    interior = (t > left) & (t < right)
    ts = np.r_[left, t[interior], right]
    data = np.r_[np.interp(left,t,signal), signal[interior], np.interp(right,t,signal)]
    return np.dot(np.diff(ts), (data[1:]+data[:-1])/2)


def match(launches, received, stop):
    """Assign at most one qualified pulse per launch in chronological order."""
    matches = {}
    used = set()
    for index, rise in enumerate(launches):
        next_rise = launches[index+1] if index+1 < len(launches) else stop
        for j, rx in enumerate(received):
            if (j not in used and 0 <= rx.rise-rise <= 100e-12
                    and rx.width >= 4e-12 and rx.rearmed <= next_rise):
                matches[index] = j
                used.add(j)
                break
    return matches, used


def typical_rate(rises):
    return 1e-9 / np.mean(np.diff(rises)) if len(rises) > 1 else None


def legacy_energy(t, v, power, rail):
    # Deliberately recreate the fixed first-delta weighting for the historical comparison.
    first_dt = t[1]-t[0]
    high_state = False
    starts = 0
    total = 0.
    for value, watts in zip(v[:-1], power[:-1]):
        if value > .20*rail and not high_state:
            high_state = True
            starts += 1
            accumulator = 0.
        if high_state:
            accumulator += watts * first_dt
            if value < .05*rail:
                total += accumulator
                high_state = False
    return total/starts*1e18 if starts else None


def analyze_fixture(data, settings):
    t, tx, rx = data[:,:3].T
    pulses_rx = pulses(t, rx, .8*settings['volts'], .2*settings['volts'], False)
    launches = [(1000 + index*400)*1e-12 for index in range(len(FIXTURES))]
    matches, _ = match(launches, pulses_rx, t[-1])
    records = []
    for index,(amp,width) in enumerate(FIXTURES):
        left = launches[index]
        peak = max(rx[(t>=left)&(t<(left+100e-12))])
        accepted = index in matches
        event = pulses_rx[matches[index]] if accepted else None
        records.append(dict(record_type='fixture',name=f'pulse_{amp:g}V_{width}ps',
                            peak_fixture_V=amp, plateau_fixture_ps=width,
                            rx_peak_V=peak, accepted=int(accepted), launch_count=1,
                            rx_width_ps=event.width*1e12 if event else None,
                            latency_max_ps=(event.rise-left)*1e12 if event else None))
    return records


def analyze_case(case):
    settings = json.loads((case/'case.json').read_text())
    record = {'record_type':'simulation', **{k:v for k,v in settings.items()
              if k not in ('simulator_version','simulator_sha256','model_sha256')}}
    trace = case/'trace.npz'
    if trace.is_file():
        with np.load(trace,allow_pickle=False) as saved:
            data = saved['samples']
    elif (case/'trace.txt.gz').is_file():
        data = np.loadtxt(case/'trace.txt.gz',skiprows=1,ndmin=2)
    else:
        return [dict(record,status='no_trace')]
    if settings['circuit']=='dc':
        scale, output, sense, current = data.T
        idx = np.argsort(sense)
        sense_dc = np.interp(.5*settings['volts'], sense[idx], scale[idx])
        out_dc = np.interp(.5*settings['volts'], output, scale)
        return [dict(record,status='complete',dc_input_trip_V=sense_dc,dc_chain_trip_V=out_dc)]
    t, tx, rx, mem, sink, i_tx, i_rx, i_sink, i_gate = data.T
    log = (case/'spice.log').read_text()
    record.update(samples=len(t), reached_ns=t[-1]*1e9, observed_max_step_ps=np.max(np.diff(t))*1e12)
    if not np.all(np.diff(t)>0) or not np.isfinite(data).all():
        return [dict(record,status='invalid_trace')]
    if not np.isclose(t[-1],settings['duration_ns']*1e-9,atol=0,rtol=1e-8) or 'aborted' in log.lower():
        return [dict(record,status='incomplete')]
    if settings['circuit']=='fixture':
        return [dict(record,status='complete'), *analyze_fixture(data,settings)]
    volts = settings['volts']
    power_tx, power_rx, power_sink = -volts * data[:,5:8].T
    source_rail = settings.get('txrail') or volts
    power_tx = -source_rail * i_tx
    left,right = 5e-9,t[-1]-.25e-9
    steady = (t>=left)&(t<right)
    launches = pulses(t,tx,.2*source_rail,.05*source_rail,True)
    outputs = pulses(t,rx,.8*volts,.2*volts,False)
    matched,used = match([pulse.rise for pulse in launches], outputs,t[-1])
    selected = [idx for idx, p in enumerate(launches) if left <= p.rise < right
                and np.isfinite(p.rearmed) and np.isfinite(p.width)]
    paired = [idx for idx in selected if idx in matched]
    false = [p for j,p in enumerate(outputs) if j not in used and left+100e-12 <= p.rise < right
             and p.width>=4e-12 and np.isfinite(p.rearmed)]
    invalid = [p for j,p in enumerate(outputs) if j not in used and left+100e-12 <= p.rise < right
               and (p.width<4e-12 or not np.isfinite(p.rearmed))]
    starts = [launches[j].rise for j in selected]
    incomplete = sum(left <= p.rise < right and not (
        np.isfinite(p.rearmed) and np.isfinite(p.width)) for p in launches)
    accepted_rises = [outputs[matched[j]].rise for j in paired]
    rate_tx = typical_rate(starts)
    rate_rx = typical_rate(accepted_rises)
    e_tx,e_rx,e_sink = [area(t,power,left,right) for power in (power_tx,power_rx,power_sink)]
    e_cycle = area(t,power_tx,starts[0],starts[-1])/(len(starts)-1) if len(starts)>1 else None
    e_hysteresis = [area(t,power_tx,launches[j].rise,launches[j].rearmed) for j in selected]
    energy_gate = np.mean(e_hysteresis)*1e18 if e_hysteresis else None
    system_cycle = None
    if len(starts)>1 and len(paired)==len(starts) and not false and not invalid and not incomplete:
        system_cycle=area(t,power_tx+power_rx+power_sink,starts[0],starts[-1])/(len(starts)-1)
    latencies = [outputs[matched[j]].rise-launches[j].rise for j in paired]
    widths = [outputs[matched[j]].width for j in paired]
    q_gate = []
    if settings['link']=='rx' and settings.get('gate_probe',True):
        for j in selected:
            p=launches[j]
            if p.peak_time > p.rise:
                q_gate.append(area(t,i_gate,p.rise,p.peak_time)/(p.peak-.2*volts))
    eligible = (settings['link']=='rx' and len(selected)>=8 and len(paired)==len(selected)
                and not false and not invalid and not incomplete and rate_rx is not None and .45<=rate_rx<=.85)
    record.update(
        status='complete', incomplete_launches=incomplete, launch_count=len(selected), accepted=len(paired) if settings['link']=='rx' else None,
        missed=len(selected)-len(paired) if settings['link']=='rx' else None,
        false_or_duplicate=len(false), unqualified_rx_excursions=len(invalid),
        launch_rate_GHz=rate_tx, accepted_rate_GHz=rate_rx,
        pass_link=eligible if settings['link']=='rx' else None,
        tx_peak_V=float(tx[steady].max()), tx_floor_V=float(tx[steady].min()),
        tx_width_ps=np.median([launches[j].width for j in selected])*1e12 if selected else None,
        rx_peak_V=float(rx[steady].max()),
        rx_width_ps=np.median(widths)*1e12 if widths else None,
        latency_max_ps=max(latencies)*1e12 if latencies else None,
        gate_effective_C_fF=np.median(q_gate)*1e15 if q_gate else None,
        tx_energy_fJ_window=e_tx*1e15, rx_energy_fJ_window=e_rx*1e15, sink_energy_fJ_window=e_sink*1e15,
        total_power_uW=(e_tx+e_rx+e_sink)/(right-left)*1e6,
        tx_hysteresis_actual_aJ=energy_gate,
        tx_full_fJ_cycle=e_cycle*1e15 if e_cycle is not None else None,
        system_full_fJ_accepted_cycle=system_cycle*1e15 if system_cycle is not None else None,
        system_fJ_per_accepted=(e_tx+e_rx+e_sink)/len(paired)*1e15 if paired else None,
        tx_fJ_per_accepted=e_tx/len(paired)*1e15 if paired else None,
        legacy_pulse_aJ=legacy_energy(t,tx,power_tx,source_rail),
    )
    return [record]


def audit_phase1(phase1):
    records = []
    references = {
        'runs111':('target_legacy','tight_0p625ps','tight_0p3125ps','tight_0p15625ps'),
        'runs107':('tight_0p625ps','tight_0p3125ps','tight_0p15625ps'),
    }
    for family, names in references.items():
        for case in names:
            data = np.loadtxt(phase1/'results'/family/case/'trace.txt.gz',skiprows=1)
            t, _, _, tx, rail, branch = data.T
            power = -rail * branch
            launches = pulses(t,tx,.2*rail[0],.05*rail[0],True)
            selected = [p for p in launches if p.rise >= 5e-9 and np.isfinite(p.rearmed)]
            rises = [p.rise for p in selected]
            e = area(t,power,rises[0],rises[-1])/(len(rises)-1)
            records.append(dict(record_type='phase1_reanalysis',name=family+'_'+case,
                                model='107' if family=='runs107' else '111',status='complete',
                                launch_count=len(rises),launch_rate_GHz=typical_rate(rises),
                                tx_full_fJ_cycle=e*1e15,
                                tx_hysteresis_actual_aJ=np.mean([area(t,power,p.rise,p.rearmed) for p in selected])*1e18,
                                legacy_pulse_aJ=legacy_energy(t,tx,power,rail[0]),
                                observed_max_step_ps=np.max(np.diff(t))*1e12))
    return records


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--runs',type=Path,nargs='+',required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--phase1',type=Path)
    args=parser.parse_args()
    records = [row for group in args.runs for case in sorted(group.iterdir())
               if (case/'case.json').is_file() for row in analyze_case(case)]
    if args.phase1:
        records.extend(audit_phase1(args.phase1))
    columns = list(dict.fromkeys(key for row in records for key in row))
    with args.out.open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=columns)
        writer.writeheader()
        writer.writerows(records)
    print(f'Scored {len(records)} records.')


if __name__ == '__main__':
    main()
