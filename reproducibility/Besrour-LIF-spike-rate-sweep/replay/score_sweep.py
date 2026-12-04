"""Apply the manuscript scorer to AC and static Besrour LIF sweep traces.

Adjacent scorer.py is the unmodified FinFET-Complete-Revision reviewer scorer,
SHA256 478cf47f99714e74f342f0c866413a455af3e055922a7d9513594d40eaa6b30c.
Pulse extraction, pairing, rate estimation and integration call that module.
"""

from collections import Counter
import gzip
from pathlib import Path

import numpy as np

from scorer import GHz, LEFT, area, complete, pair, pulses


RAIL_V = 0.61
GUARD_S = 250e-12
WIDTH_PS = 4
DEADLINE_PS = 100
WRDATA_COLUMNS = (
    "time", "v(tx)", "v(rxout)", "v(mem)", "v(sinkout)",
    "i(vtx)", "i(vrx)", "i(vsink)", "i(vsense)",
)
RAILS = ("tx", "rx", "load")


def read_trace(path):
    """Read the original wrdata columns, checking the header before scoring."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as src:
        header = tuple(src.readline().lower().split())
        if header != WRDATA_COLUMNS:
            raise ValueError(f"Unexpected header in {path}: {header}")
        return np.loadtxt(src, ndmin=2)


def score_trace(samples, *, receiver, input_nA, t_stop_s, bias_uW=None):
    """Return a row and the per-launch event records (times in ns, widths in ps).

    The caller verifies the simulator log for this trace. This function also
    requires that the actual final timestamp matches t_stop_s to text precision.
    An interval-based rate needs two events. A count/window rate is provided
    separately for sparse trains. bias_uW is the zero-stimulus AC RX rail
    power, used as a common analytical reference for either receiver's rate.
    """
    data = np.asarray(samples)
    if data.ndim != 2 or data.shape[1] != len(WRDATA_COLUMNS) or len(data) < 2:
        raise ValueError(f"Expected an N x 9 wrdata trace, received {data.shape}")
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite waveform data")
    time = data[:, 0]
    if np.any(np.diff(time) <= 0):
        raise ValueError("Transient sample times must be strictly increasing")
    if not np.isclose(time[-1], t_stop_s, rtol=8*np.finfo(float).eps, atol=0):
        raise ValueError(f"Incomplete transient: {time[-1]:.17g} vs {t_stop_s:.17g} s")

    right = time[-1] - GUARD_S
    duration_ns = (right - LEFT) * 1e9
    launches = pulses(time, data[:, 1], .20*RAIL_V, .05*RAIL_V, True)
    outputs = pulses(time, data[:, 2], .80*RAIL_V, .20*RAIL_V, False)
    result = pair(launches, outputs, right, time[-1], width=WIDTH_PS, deadline=DEADLINE_PS)
    indices = [i for i in result.qualified if i in result.pairs]
    raw = [p.rise for p in outputs if LEFT <= p.rise < right
           and complete(p) and p.width >= WIDTH_PS * 1e-12]
    accepted = len(indices)
    n_launches = len(result.events)
    rate = GHz([result.pairs[i].rise for i in indices])
    outcomes = Counter(event["outcome"] for event in result.events)

    if n_launches == 0:
        status = "no_launches"
    elif accepted == 0:
        status = "failed"
    elif accepted < n_launches:
        status = "partial"
    elif result.unmatched or result.excursions:
        status = "defects"
    else:
        status = "pass"

    cycle_intervals = accepted - 1 if status == "pass" and accepted >= 2 else 0
    row = dict(
        receiver=receiver, input_nA=input_nA, contract_status=status,
        nominal_screen_pass=int(status == "pass" and accepted >= 8
                                and rate is not None and .45 <= rate <= .85),
        N_launches=n_launches, N_accepted=accepted, N_raw=len(raw),
        f_accepted_GHz=rate, f_raw_GHz=GHz(raw),
        f_launch_GHz=GHz([launches[i].rise for i in result.qualified]),
        accepted_count_rate_GHz=accepted / duration_ns,
        raw_count_rate_GHz=len(raw) / duration_ns,
        launch_count_rate_GHz=n_launches / duration_ns,
        N_cycle_intervals=cycle_intervals, N_missed=outcomes["missed"],
        N_ambiguous=outcomes["ambiguous"],
        N_unresolved_launch=outcomes["unresolved_launch"],
        N_unresolved_output=outcomes["unresolved_output"],
        N_unmatched_qualified=int(result.unmatched),
        N_unmatched_excursions=int(result.excursions),
        window_start_ns=LEFT * 1e9, window_end_ns=right * 1e9,
        cycle_start_ns=None, cycle_end_ns=None, t_stop_ns=t_stop_s * 1e9,
        t_final_ns=time[-1] * 1e9, samples=len(data),
    )

    # Constant metered rails make -V*I piecewise linear on the adaptive grid.
    # Source-to-load work on the 0 V sense probe is zero and is excluded.
    powers = -RAIL_V * data[:, 5:8]
    fixed_work = [area(time, p, LEFT, right) * 1e15 for p in powers.T]
    cycle_work = [None] * len(RAILS)
    if cycle_intervals:
        start, end = launches[indices[0]].rise, launches[indices[-1]].rise
        row.update(cycle_start_ns=start * 1e9, cycle_end_ns=end * 1e9)
        cycle_work = [area(time, p, start, end) * 1e15 for p in powers.T]

    for i, rail in enumerate(RAILS):
        row[f"W_fixed_{rail}_fJ"] = fixed_work[i]
        row[f"E_fixed_{rail}_fJ"] = fixed_work[i] / accepted if accepted else None
        row[f"E_cycle_{rail}_fJ"] = cycle_work[i] / cycle_intervals if cycle_intervals else None
    row.update(
        W_fixed_total_fJ=sum(fixed_work),
        E_fixed_total_fJ=sum(fixed_work) / accepted if accepted else None,
        E_cycle_total_fJ=sum(cycle_work) / cycle_intervals if cycle_intervals else None,
        P_rx_uW=fixed_work[1] / duration_ns, P_bias_uW=bias_uW,
        bias_per_accept_fJ=bias_uW / rate if bias_uW is not None and rate is not None else None,
    )
    return row, result.events
