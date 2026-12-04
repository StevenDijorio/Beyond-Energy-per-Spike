#!/usr/bin/env python3
"""Construct and run the frozen Phase 2 matrix, preserving all case inputs."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
import gzip
from hashlib import file_digest
import json
import os
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parent
TIGHT = 'reltol=1e-5 abstol=1e-14 vntol=1e-8'
TRACE = 'v(tx) v(rxout) v(mem) v(sinkout) i(Vtx) i(Vrx) i(Vsink) i(Vsense)'
FIXTURES = [(amplitude, width) for amplitude in (.22, .28, .34, .61)
            for width in (6, 12, 24)]


@dataclass(frozen=True)
class Case:
    name: str
    circuit: str = 'ah'
    link: str = 'rx'
    cap_wire_fF: float = .025
    cap_timing_fF: float = .6
    volts: float = .61
    current_nA: float = 100.
    temp_C: float = 27.
    step_ps: float = .625
    duration_ns: float = 25.
    method: str = 'trap'
    tight: bool = True
    model: str = '111'
    receiver_fins: int = 0
    gate_probe: bool = True


def pulse_fixture():
    points = ['0 0']
    for index, (amplitude, width) in enumerate(FIXTURES):
        start_ps = 1000 + index * 400
        points.extend([f'{start_ps}p 0', f'{start_ps+2}p {amplitude}',
                       f'{start_ps+2+width}p {amplitude}', f'{start_ps+4+width}p 0'])
    return 'Vfixture tx txsup PWL(' + ' '.join(points) + ')\n'


def netlist(case):
    circuit = 'Vfixture tx txsup 0\n'
    if case.circuit in ('ah', 'base'):
        block = 'axon_hillock.inc' if case.circuit == 'ah' else 'relaxation_encoder.inc'
        circuit = f'Istim txsup mem {case.current_nA:g}n\n' + (ROOT/'netlists'/block).read_text()
    fixture = case.circuit in ('fixture', 'dc')
    rx = """Vsense tx rxin 0
Xrx rxin rxout rxsup receiver
Cout rxout 0 0.10f
Xsink rxout sinkout sinksupply inv_restore
"""
    if not case.gate_probe:
        rx = rx.replace('Vsense tx rxin 0', 'Vsense disconnected 0 0').replace('Xrx rxin', 'Xrx tx')
    if case.receiver_fins:
        rx = rx.replace('rxsup receiver\n', f'rxsup receiver_ratio{case.receiver_fins}\n')
    if case.link == 'rx' and not fixture:
        rx += f'Cwire tx 0 {case.cap_wire_fF:g}f\n'
    if case.link != 'rx':
        rx = 'Vsense tx probe_end 0\nRprobe probe_end 0 1e20\nVout rxout 0 0\nVsk sinkout 0 0\n'
        if case.link == 'cap':
            rx += f'Cwire tx 0 {case.cap_wire_fF:g}f\n'
    if fixture:
        # In fixture DC/PWL, Vtx becomes a 0-V rail-current sense in series with the source.
        if case.circuit == 'fixture':
            circuit = pulse_fixture()
        circuit += 'Vmem mem 0 0\n'
    deck = f"""* Phase 2 case {case.name}
.include card.sp
.include blocks.inc
.param timing_ff={case.cap_timing_fF:.12g}
.temp {case.temp_C:g}
.options method={case.method} {TIGHT if case.tight else ''}
Vtx txsup 0 {0 if fixture else case.volts:g}
Vrx rxsup 0 {case.volts:g}
Vsink sinksupply 0 {case.volts:g}
{circuit}
{rx}
.ic v(mem)=0
.control
set osdi_enabled
pre_osdi device.osdi
set wr_vecnames
set wr_singlescale
set numdgt=16
"""
    if case.circuit == 'dc':
        command = f'dc Vfixture 0 {case.volts} 0.001\nwrdata trace.txt v(rxout) v(xrx.sense) i(vrx)'
    else:
        tran = f'tran 0.04n {case.duration_ns:g}n 0 {case.step_ps:g}p UIC'
        command = f'{tran}\nwrdata trace.txt {TRACE}'
    return f'{deck}{command}\nquit\n.endc\n.end\n'


def cases(stage, timing, receiver_fins):
    if stage == 'pilot':
        return [
            Case('receiver_dc', 'dc'),
            Case('receiver_pulse_fixture', 'fixture', duration_ns=6, step_ps=.3125),
            Case('ah_iso_step625', link='none', duration_ns=20),
            Case('ah_iso_step3125', link='none', step_ps=.3125, duration_ns=20),
            Case('ah_iso_step15625', link='none', step_ps=.15625, duration_ns=20),
            Case('ah_iso_gear3125', link='none', step_ps=.3125, method='gear', duration_ns=20),
            Case('ah_iso_default625', link='none', tight=False, duration_ns=20),
            *[Case(f'ah_cap_{c:g}', link='cap', cap_wire_fF=c) for c in (.025, .10, .25)],
            *[Case(f'ah_rx_{c:g}', cap_wire_fF=c) for c in (.025, .10, .25)],
            *[Case(f'base_cal_{c:g}', circuit='base', cap_timing_fF=c) for c in (.20, .40, .60, .80, 1.00)],
        ]
    if stage == 'interpolate':
        return [Case('base_cal_interpolated', circuit='base', cap_timing_fF=timing)]
    if stage == 'explore_pilot':
        return [Case(f'exp_ah_ratio{n}', receiver_fins=n) for n in (1,2)]
    if stage == 'explore_cal':
        return [
            Case(f'exp_base_cal_{c:g}', circuit='base', cap_timing_fF=c, receiver_fins=receiver_fins)
            for c in (.20,.40)
        ]
    if stage == 'explore_final':
        return [Case(f'exp_{c}_{step:g}ps', circuit=c, cap_timing_fF=timing,
                     receiver_fins=receiver_fins, step_ps=step)
                for c in ('ah','base') for step in (.625,.3125,.15625)]
    if stage == 'model_check':
        return [
            Case('ah107_trap15625', model='107', step_ps=.15625),
            Case('ah107_gear3125', model='107', step_ps=.3125, method='gear'),
            Case('ah107_direct_trap3125', model='107', step_ps=.3125, gate_probe=False),
            Case('ah107_direct_trap15625', model='107', step_ps=.15625, gate_probe=False),
            Case('ah111_direct_trap3125', step_ps=.3125, gate_probe=False),
        ]
    nominal = [Case('ah_nom'), Case('base_nom', circuit='base', cap_timing_fF=timing)]
    stage_cases = []
    for case in nominal:
        for suffix, changes in [
            ('fine', {'step_ps': .3125}), ('finest', {'step_ps': .15625}),
            ('gear', {'step_ps': .3125, 'method': 'gear'}),
            ('default', {'step_ps': .625, 'tight': False}),
            ('idle', {'current_nA': 0.}),
            ('v055', {'volts': .55}), ('v067', {'volts': .67}),
            ('t00', {'temp_C': 0.}), ('t85', {'temp_C': 85.}),
            ('i80', {'current_nA': 80.}), ('i120', {'current_nA': 120.}),
        ]:
            stage_cases.append(replace(case, name=f'{case.name}_{suffix}', **changes))
    stage_cases.append(Case('ah_nom_model107', model='107', step_ps=.3125))
    return stage_cases


def sha(path):
    with path.open('rb') as stream:
        return file_digest(stream, 'sha256').hexdigest()


def job(case, output, engine44, engine47):
    folder = output / case.name
    folder.mkdir(exist_ok=False)
    engine = engine44 if case.model == '111' else engine47
    model_name = 'bsimcmg111_osdi03.osdi' if case.model == '111' else 'bsimcmg107.osdi'
    model = ROOT / 'models' / model_name
    config = {**asdict(case), 'simulator_sha256': sha(engine), 'model_sha256': sha(model),
              'simulator_version': subprocess.check_output([engine, '--version'], text=True).strip()}
    (folder/'case.json').write_text(json.dumps(config, indent=2)+'\n')
    shutil.copyfile(ROOT / 'models' / f'card{case.model}.sp', folder/'card.sp')
    shutil.copyfile(ROOT/'netlists/blocks.inc', folder/'blocks.inc')
    shutil.copyfile(model, folder/'device.osdi')
    (folder/'case.cir').write_text(netlist(case))
    with (folder/'spice.log').open('w') as log:
        try:
            result = subprocess.run([engine, '-b', '-n', 'case.cir'], cwd=folder, timeout=130,
                                    env={**os.environ, 'OMP_THREAD_LIMIT': '1'},
                                    stdout=log, stderr=subprocess.STDOUT)
            log.write(f'\nProcess exit code {result.returncode}\n')
        except subprocess.TimeoutExpired:
            log.write('\nTimed out after 130 seconds\n')
    trace = folder/'trace.txt'
    if trace.exists():
        with trace.open('rb') as source, gzip.open(folder/'trace.txt.gz','wb',compresslevel=4) as dest:
            shutil.copyfileobj(source,dest)
        trace.unlink()
    (folder/'device.osdi').unlink()
    print(case.name, flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--stage', choices=['pilot','interpolate','validation','explore_pilot','explore_cal','explore_final','model_check'], required=True)
    parser.add_argument('--out', required=True, type=Path)
    parser.add_argument('--ng44', required=True, type=Path)
    parser.add_argument('--ng47', required=True, type=Path)
    parser.add_argument('--timing', type=float)
    parser.add_argument('--receiver-fins', type=int, choices=(1,2))
    parser.add_argument('--jobs', type=int, default=4)
    parser.add_argument('--only', nargs='+')
    args = parser.parse_args()
    if args.stage in ('interpolate','validation','explore_final') and (args.timing is None or args.timing <= 0):
        parser.error('provide --timing for the saved calibration choice')
    if args.stage in ('explore_cal','explore_final') and args.receiver_fins is None:
        parser.error('provide --receiver-fins for the saved exploratory choice')
    matrix = cases(args.stage,args.timing,args.receiver_fins)
    if args.only:
        missing = set(args.only) - {case.name for case in matrix}
        if missing:
            parser.error(f'unknown cases: {sorted(missing)}')
        matrix = [case for case in matrix if case.name in args.only]
    args.out.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda case: job(case, args.out.resolve(), args.ng44.resolve(), args.ng47.resolve()), matrix))


if __name__ == '__main__':
    main()
