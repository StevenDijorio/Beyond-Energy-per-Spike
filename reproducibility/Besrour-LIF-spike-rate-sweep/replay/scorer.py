"""Manuscript pulse extraction, clipped quadrature and corrected event pairing.

Functions reproduced from engineering/core/analyze.py and score_followup.py.
"""
from dataclasses import dataclass

import numpy as np

LEFT = 5e-9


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


def GHz(times):
    return 1e-9 / np.mean(np.diff(times)) if len(times) > 1 else None


def complete(pulse):
    return np.isfinite(pulse.width) and np.isfinite(pulse.rearmed)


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
