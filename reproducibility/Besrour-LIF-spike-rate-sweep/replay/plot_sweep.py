#!/usr/bin/env python3
"""Render the Besrour LIF sweep and duration checks in the manuscript's style."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import numpy as np


OUTPUTS = Path(__file__).resolve().parents[1]
STYLES = {"AC": ("#a84315", "o"), "static": ("#12588c", "s")}
LABELS = {"AC": "AC-coupled LIF", "static": "Static LIF"}
STATES = {
    "pass": ("o", "#25262a", "All accepted"),
    "partial": ("^", "#a84315", "Partial"),
    "failed": ("x", "#a84315", "Failed"),
    "defects": ("D", "#a84315", "Scorer defects"),
    "no_launches": ("o", "white", "No launches"),
}


def number(row, key):
    value = row[key]
    return float(value) if value and value.lower() not in {"none", "null"} else math.nan


def log_ticks(axis, lo, hi):
    ticks = [
        m * 10.0**e
        for e in range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1)
        for m in (1, 2, 5)
        if lo <= m * 10.0**e <= hi
    ]
    if len(ticks) < 3:
        ticks = [
            m * 10.0**e
            for e in range(math.floor(math.log10(lo)), math.ceil(math.log10(hi)) + 1)
            for m in range(1, 10)
            if lo <= m * 10.0**e <= hi
        ]
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
    axis.set_minor_formatter(NullFormatter())


def legend_handle(marker, color, *, edge=None):
    return Line2D([], [], ls="none", marker=marker, markersize=4.5,
                  markerfacecolor=color, markeredgecolor=edge or color)


def draw_qualification(ax, rows, stops):
    currents = sorted({float(r["input_nA"]) for r in rows})
    indices = [(stop, receiver) for stop in stops for receiver in STYLES]
    indexed = {(number(r, "t_stop_ns"), r["receiver"], float(r["input_nA"])): r for r in rows}
    if len(indexed) != len(rows):
        raise ValueError("Expected one observation per receiver, current and duration")
    states_used = set()
    missing = False
    for y, (stop, receiver) in enumerate(indices):
        for col, current in enumerate(currents):
            row = indexed.get((stop, receiver, current))
            if row is None:
                ax.text(col, y, "–", color="#888888", va="center", ha="center", fontsize=8)
                missing = True
                continue
            state = row["contract_status"]
            marker, color, _ = STATES[state]
            states_used.add(state)
            marker_x = col - .22
            ax.plot(marker_x, y, marker=marker, ls="none", markersize=4.2,
                    markeredgewidth=.85, markeredgecolor="#555555" if color == "white" else color,
                    markerfacecolor=color)
            ax.text(marker_x + .12, y, f"{row['N_accepted']}/{row['N_launches']}",
                    va="center", ha="left", fontsize=8)
    ax.set_xlim(-.48, len(currents) - .45)
    ax.set_ylim(len(indices) - .4, -.6)
    row_labels = [f"{stop:g} ns · {receiver.capitalize() if receiver == 'static' else receiver}"
                  for stop, receiver in indices]
    ax.set_yticks(range(len(indices)), row_labels, fontsize=8)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks(range(len(currents)), [f"{v:g}" for v in currents])
    ax.set_xlabel(r"Input current $I_{\mathrm{in}}$ (nA)")
    for i in range(len(currents) - 1):
        ax.axvline(i + .5, color="#eeeeee", lw=.6, zorder=-1)
    for i in range(len(indices) - 1):
        ax.axhline(i + .5, color="#eeeeee" if i % 2 == 0 else "#bbbbbb", lw=.6, zorder=-1)
    ax.set_title("(c) Receiver qualification (accepted / launched)", loc="left", fontsize=9)
    for stop in reversed(stops):
        if all(indexed.get((stop, receiver, 2), {}).get("N_cycle_intervals") == "1"
               for receiver in STYLES):
            ax.set_title(f"{stop:g} ns at 2 nA: one complete interval per link.",
                         loc="right", fontsize=8)
            break
    handles, labels = [], []
    for key, (marker, color, label) in STATES.items():
        if key in states_used:
            handles.append(legend_handle(marker, color, edge="#555555" if color == "white" else color))
            labels.append(label)
    if missing:
        handles.append(legend_handle("_", "#888888"))
        labels.append("Untested")
    return handles, labels


def make_figure(csv_paths, out):
    rows = []
    for csv_path in csv_paths:
        with csv_path.open(newline="") as file:
            rows.extend(csv.DictReader(file))
    for row in rows:
        row["receiver"] = {"ac": "AC", "static": "static"}[row["receiver"].lower()]
    stops = sorted({number(r, "t_stop_ns") for r in rows})
    idle = next(r for r in rows if r["receiver"] == "AC" and float(r["input_nA"]) == 0
                and number(r, "t_stop_ns") == stops[0])
    bias = number(idle, "P_rx_uW")
    rates = [number(r, "f_accepted_GHz") for r in rows if int(r["N_accepted"]) >= 2]
    if not rates or not all(math.isfinite(r) and r > 0 for r in rates):
        raise ValueError("Need positive interval rates from at least two accepted events")
    x_min, x_max = min(rates), max(rates)
    span = np.geomspace(x_min, x_max, 300)
    xlim = (x_min / 1.16, x_max * 1.16)
    energy = [number(r, key) for r in rows if int(r["N_accepted"]) >= 2
              for key in ("E_cycle_total_fJ", "E_fixed_total_fJ")]
    finite = [e for e in energy if math.isfinite(e) and e > 0]
    ylim = (min(*finite, bias / x_max) / 1.22, max(*finite, bias / x_min) * 1.22)
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42, "axes.linewidth": .7})
    fig = plt.figure(figsize=(7.25, 4.15 + .5 * len(stops)))
    grid = fig.add_gridspec(2, 2, height_ratios=(3.2, len(stops)), left=.125, right=.98,
                            top=.85, bottom=.148, hspace=.68, wspace=.32)
    a = fig.add_subplot(grid[0, 0])
    b = fig.add_subplot(grid[0, 1], sharex=a, sharey=a)
    for ax, key, title in ((a, "E_cycle_total_fJ", "(a) Accepted cycles"),
                           (b, "E_fixed_total_fJ", "(b) Fixed observation window")):
        ax.set(xscale="log", yscale="log", xlim=xlim, ylim=ylim)
        log_ticks(ax.xaxis, *xlim)
        log_ticks(ax.yaxis, *ylim)
        ax.set_title(title, fontsize=9, loc="left")
        ax.set_xlabel(r"Accepted spike rate $f_{\mathrm{accepted}}$ (GHz)")
        ax.set_ylabel("Energy (fJ/cycle)" if ax is a else "Energy (fJ/accept)")
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
        ax.plot(span, bias / span, color="#505050", lw=1.2, ls="--", zorder=1)
        for receiver, (color, marker) in STYLES.items():
            for i, stop in enumerate(stops):
                selected = [r for r in rows if r["receiver"] == receiver and number(r, "t_stop_ns") == stop
                            and int(r["N_accepted"]) >= 2 and math.isfinite(number(r, key))]
                ax.plot([number(r, "f_accepted_GHz") for r in selected],
                        [number(r, key) for r in selected], color=color, marker=marker,
                        ls="none", markersize=4.6 if i == 0 else 6.2, markeredgecolor=color,
                        markerfacecolor=color if i == 0 else "none", markeredgewidth=.9)
    handles, labels = [], []
    for receiver, (color, marker) in STYLES.items():
        for i, stop in enumerate(stops):
            if any(r["receiver"] == receiver and number(r, "t_stop_ns") == stop
                   and int(r["N_accepted"]) >= 2 for r in rows):
                handles.append(legend_handle(marker, color if i == 0 else "none", edge=color))
                labels.append(f"{LABELS[receiver]}, {stop:g} ns")
    handles.append(Line2D([], [], ls="--", lw=1.2, color="#505050"))
    labels.append(rf"$P_{{\mathrm{{bias}}}}/f_{{\mathrm{{accepted}}}}$  ($P_{{\mathrm{{bias}}}}$ = {bias:.3g} µW)")
    fig.legend(handles, labels,
               loc="upper center", bbox_to_anchor=(.5, .997),
               frameon=False, ncols=3, handlelength=1.8, columnspacing=1.6)
    status_handles, status_labels = draw_qualification(fig.add_subplot(grid[1, :]), rows, stops)
    fig.legend(status_handles, status_labels, loc="lower center", bbox_to_anchor=(.5, .005),
               frameon=False, ncols=len(status_handles), handlelength=.9,
               columnspacing=1.6, fontsize=8)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "spike_rate_sweep.pdf",
                metadata={"Title": "Besrour LIF energy and receiver qualification versus firing rate"})
    fig.savefig(out / "spike_rate_sweep.png", dpi=320)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="?", type=Path, default=OUTPUTS / "sweep_full.csv")
    parser.add_argument("--extended", type=Path,
                        help="Duration-check CSV (defaults to adjacent sweep_extended_full.csv when present)")
    parser.add_argument("--output-dir", type=Path, default=OUTPUTS)
    args = parser.parse_args()
    extended = args.extended or args.csv.with_name("sweep_extended_full.csv")
    csv_paths = [args.csv, extended] if args.extended or extended.exists() else [args.csv]
    make_figure(csv_paths, args.output_dir)
