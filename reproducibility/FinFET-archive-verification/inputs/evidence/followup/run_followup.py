#!/usr/bin/env python3
"""Run controlled copies of the archived decks and preserve complete waveforms."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

import numpy as np

HERE = Path(__file__).resolve().parent
GRID = tuple(f'0.{n:03}' for n in range(350, 451, 10))
MODEL = 'bsimcmg111_osdi03.osdi'
ENGINE_SHA = '5854f6506e3e54e0553b687401a5d82aec82229c2c28a93b7eb37b6e079dda84'


def sha(path):
    return hashlib.file_digest(path.open('rb'), 'sha256').hexdigest()


def substitute(deck, pattern, value):
    deck, count = re.subn(pattern, value, deck, flags=re.M)
    if count != 1:
        raise ValueError((pattern, count))
    return deck


def simulate(spec, archive, engine):
    name, template, capacitance, step, method = spec
    src = archive / 'results' / template
    dst = HERE / 'runs' / name
    dst.mkdir(parents=True, exist_ok=False)
    original = (src / 'case.cir').read_text()
    deck = original
    meta = json.loads((src / 'case.json').read_text())
    if capacitance is not None:
        deck = substitute(deck, r'^C1 mem 0 [\d.]+f$', f'C1 mem 0 {capacitance}f')
        deck = substitute(deck, r'^\.param timing_ff=[\d.]+$', f'.param timing_ff={capacitance}')
        meta.update(cap=float(capacitance), cap_timing_fF=float(capacitance))
    if step is not None:
        deck = substitute(deck, r'^(tran 0\.04n 25n 0 )[\d.]+p UIC$', rf'\g<1>{step}p UIC')
        meta.update(step=float(step), step_ps=float(step))
    if method is not None:
        deck = substitute(deck, r'^\.options method=trap ', f'.options method={method} ')
        meta.update(method=method)
    meta.update(name=name, source_case=template, source_deck_sha256=sha(src / 'case.cir'),
                simulator_sha256=sha(engine), model_sha256=sha(archive / 'models' / MODEL))
    (dst / 'case.cir').write_text(deck)
    (dst / 'case.json').write_text(json.dumps(meta, indent=2) + '\n')
    with (dst / 'spice.log').open('w') as log:
        run = subprocess.run([engine, '-b', '-n', 'case.cir'], cwd=dst, stdout=log,
                             stderr=subprocess.STDOUT, env={**os.environ, 'OMP_THREAD_LIMIT': '1'},
                             timeout=180)
    trace = dst / 'trace.txt'
    with trace.open() as f:
        columns = f.readline().split()
        data = np.loadtxt(f, ndmin=2)
    log = (dst / 'spice.log').read_text()
    if (run.returncode or 'aborted' in log.lower() or 'error:' in log.lower()
            or not np.isfinite(data).all() or not np.all(np.diff(data[:, 0]) > 0)
            or not np.isclose(data[-1, 0], 25e-9, rtol=1e-10, atol=0)):
        raise RuntimeError(f'Incomplete or invalid transient in {dst}')
    np.savez_compressed(dst / 'trace.npz', samples=data, columns=columns)
    trace.unlink()
    if (dst / 'bias.txt').exists():
        with (dst / 'bias.txt').open() as f:
            columns = f.readline().split()
            bias = np.loadtxt(f, ndmin=2)
        np.savez_compressed(dst / 'bias.npz', samples=bias, columns=columns)
        (dst / 'bias.txt').unlink()
    print(name, len(data), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('archive', type=Path)
    parser.add_argument('engine', type=Path)
    parser.add_argument('phase', choices=['grid', 'thermal', 'selected'])
    args = parser.parse_args()
    archive, engine = args.archive.resolve(), args.engine.resolve()
    if sha(engine) != ENGINE_SHA:
        raise ValueError('Simulator differs from the archived ngspice 44.2 binary')
    for dirname, filenames in [('models', ['card111.sp', MODEL]), ('netlists', ['blocks.inc'])]:
        dest = HERE / dirname
        dest.mkdir(exist_ok=True)
        for filename in filenames:
            source = archive / dirname / filename
            target = dest / filename
            if target.exists() and sha(source) != sha(target):
                raise ValueError(f'Copied input differs from archive: {target}')
            if not target.exists():
                target.write_bytes(source.read_bytes())
    if args.phase == 'grid':
        specs = [(f'lif_grid_{cap}', 'lif_pair_low_rx_0.15625', cap, None, None) for cap in GRID]
        specs += [('lif_reference_replay', 'lif_pair_normal_rx_0.15625', None, None, None)]
    elif args.phase == 'thermal':
        specs = [('ah_thermal_60_trap_0.15625', 'ah_thermal_60', None, '0.15625', None)]
        specs += [(f'ah_thermal_{temp}_{method}_0.078125', f'ah_thermal_{temp}', None, '0.078125', method)
                  for temp in (60, 85) for method in ('trap', 'gear')]
    else:
        selection = json.loads((HERE / 'selection.json').read_text())
        cap = selection['capacitance_fF']
        specs = [(f'lif_selected_{cap}_rx_fine', 'lif_pair_low_rx_0.15625', cap, '0.078125', None),
                 (f'lif_selected_{cap}_isolated', 'lif_pair_low_none_0.15625', cap, None, None),
                 (f'lif_selected_{cap}_isolated_fine', 'lif_pair_low_none_0.15625', cap, '0.078125', None)]
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda spec: simulate(spec, archive, engine), specs))


if __name__ == '__main__':
    main()
