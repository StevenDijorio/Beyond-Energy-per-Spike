"""Run the archived LIF decks, verify ngspice completion, and retain lossless traces."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import zlib

import numpy as np

ROOT = Path(__file__).resolve().parent
CURRENTS = (100, 75, 50, 35, 25, 15, 10, 5, 2, 0)
COLS = 'time v(tx) v(rxout) v(mem) v(sinkout) i(vtx) i(vrx) i(vsink) i(vsense)'.split()
DIGESTS = {
    'templates/ac.cir': 'cf129597585ea4c60516f1a2f9cf89a53b568e9951f801b1474188a3f86d1c8e',
    'templates/static.cir': 'ff892ee9f2d1ecd13e49d1e904376b93de075036c6cc98b9c9eda4eba1c8c2df',
    'models/card111.sp': 'b7cabd3ff4d7439bc5716d93a0f5aea8e0a75f3a8430db3ef85c35ca0440625a',
    'models/bsimcmg111_osdi03.osdi': '58a7f8b2e8746f26531b23529e60f7a6ed4181dc5a4e3f92f7fd0f0a5a296d35',
    'netlists/blocks.inc': 'd0ffd8719f453c70952ef717da2fbd12fd9d29c8bae7fab80739dc4961739f98',
}
NG_SHA256 = '5854f6506e3e54e0553b687401a5d82aec82229c2c28a93b7eb37b6e079dda84'
FATAL = re.compile(r'timestep too small|abort(?:ed)?|fatal error|^\s*error\s*:', re.I | re.M)


def digest(content):
    return hashlib.sha256(content).hexdigest()


def check_inputs(require_models=True):
    for name, expected in DIGESTS.items():
        if not require_models and name.startswith('models/') and not (ROOT / name).exists():
            continue
        if digest((ROOT / name).read_bytes()) != expected:
            raise ValueError(f'Input checksum mismatch: {name}')


def numeric_label(value):
    # Preserve distinct floating-point inputs in paths while keeping nominal 100nA_25ns names.
    return repr(float(value) or 0.0).removesuffix('.0')


def validate_case(receiver, current, stop):
    if receiver not in ('ac', 'static'):
        raise ValueError(f'Unknown receiver: {receiver}')
    if not math.isfinite(current) or current < 0 or (current > 0 and current * 1e-9 == 0):
        raise ValueError('Input current must be finite and nonnegative in amperes.')
    if not math.isfinite(stop) or stop <= 5.25:
        raise ValueError('Stop time must be finite and above 5.25 ns.')


def case_dir(receiver, current, stop):
    validate_case(receiver, current, stop)
    return ROOT / 'runs' / f'{receiver}_{numeric_label(current)}nA_{numeric_label(stop)}ns'


def deck_text(receiver, current, stop):
    validate_case(receiver, current, stop)
    template = (ROOT / 'templates' / f'{receiver}.cir').read_text()
    # ngspice receives an unambiguous decimal mantissa plus its engineering suffix.
    current_text = format(Decimal(numeric_label(current)), 'f')
    stop_text = format(Decimal(numeric_label(stop)), 'f')
    return template.replace('Istim net1 0 100n\n', f'Istim net1 0 {current_text}n\n').replace(
        'tran 0.04n 25n ', f'tran 0.04n {stop_text}n ')


def validate_log(folder, code):
    log = (folder / 'spice.log').read_text(errors='replace')
    error = FATAL.search(log)
    rows = re.findall(r'No\. of Data Rows\s*:\s*(\d+)', log, re.I)
    if code or error or len(rows) != 1 or 'ngspice-44.2 done' not in log.lower():
        raise ValueError(f'Incomplete or failed ngspice run in {folder}: code={code}, '
                         f'error={error.group() if error else None}, rows={rows}')
    return int(rows[0])


def validate_samples(data, rows, stop):
    if (data.shape != (rows, len(COLS)) or rows < 2 or not np.isfinite(data).all()
            or not np.all(np.diff(data[:, 0]) > 0)):
        raise ValueError('Invalid waveform shape, values, or timestamp ordering')
    if not math.isclose(data[-1, 0], stop * 1e-9, rel_tol=8*np.finfo(float).eps):
        raise ValueError(f'Trace ended at {data[-1, 0]} s, expected {stop} ns')


def pack_completed(folder, receiver, current, stop, code):
    rows = validate_log(folder, code)
    trace = folder / 'trace.txt'
    with trace.open() as stream:
        columns = stream.readline().split()
        if [col.lower() for col in columns] != COLS:
            raise ValueError(f'Unexpected wrdata columns: {columns}')
        data = np.ascontiguousarray(np.loadtxt(stream), dtype='<f8')
    validate_samples(data, rows, stop)
    bits = data.view('<u8').copy()
    bits[1:] = bits[1:] ^ bits[:-1]
    packed = zlib.compress(bits.view('u1').T.copy().tobytes(), 4)
    (folder / 'trace.xor').write_bytes(packed)
    metadata = dict(receiver=receiver, input_nA=current, t_stop_ns=stop,
                    last_sample_s=float(data[-1, 0]), rows=rows, columns=columns,
                    max_step_ps=float(np.max(np.diff(data[:, 0])) * 1e12),
                    sha256_raw_f64le=digest(data.tobytes()), trace_txt_sha256=digest(trace.read_bytes()),
                    deck_sha256=digest((folder / 'case.cir').read_bytes()),
                    log_sha256=digest((folder / 'spice.log').read_bytes()),
                    simulator_sha256=NG_SHA256, returncode=code,
                    normal_completion=True, timestep_too_small=False)
    temp = folder / 'run.json.tmp'
    temp.write_text(json.dumps(metadata, indent=2) + '\n')
    temp.replace(folder / 'run.json')
    read_case(folder)
    trace.unlink()
    print(f'Verified {folder.name}: {rows} rows, t_end={data[-1, 0]:.17g} s', flush=True)


def read_case(folder):
    meta = json.loads((folder / 'run.json').read_text())
    if (digest((folder / 'spice.log').read_bytes()) != meta['log_sha256']
            or digest((folder / 'case.cir').read_bytes()) != meta['deck_sha256']
            or (folder / 'case.cir').read_text() != deck_text(meta['receiver'], meta['input_nA'], meta['t_stop_ns'])):
        raise ValueError(f'Log or deck mismatch: {folder}')
    rows = validate_log(folder, meta['returncode'])
    buf = zlib.decompress((folder / 'trace.xor').read_bytes())
    bits = np.frombuffer(buf, 'u1').reshape(len(COLS)*8, rows).T.copy().view('<u8')
    np.bitwise_xor.accumulate(bits, axis=0, out=bits)
    data = bits.view('<f8')
    if digest(data.tobytes()) != meta['sha256_raw_f64le']:
        raise ValueError(f'Waveform checksum mismatch: {folder}')
    validate_samples(data, rows, meta['t_stop_ns'])
    checks = (meta['rows'] == rows, meta['last_sample_s'] == data[-1, 0],
              [c.lower() for c in meta['columns']] == COLS,
              meta['max_step_ps'] == float(np.max(np.diff(data[:, 0])) * 1e12),
              meta['normal_completion'] is True, meta['timestep_too_small'] is False,
              meta['simulator_sha256'] == NG_SHA256)
    if not all(checks):
        raise ValueError(f'Run metadata disagrees with verified waveform or simulator: {folder}')
    return meta, data


def verify_runtime(container):
    details = json.loads(subprocess.check_output(['docker', 'inspect', container]))[0]
    mounts = [m for m in details['Mounts'] if m['Destination'] == '/sweep' and m['Type'] == 'bind']
    if not details['State']['Running'] or len(mounts) != 1 or not mounts[0]['RW']:
        raise ValueError('Expected a running simulator container with a writable bind mount at /sweep.')
    mount = Path(mounts[0]['Source']).resolve()
    if not ROOT.is_relative_to(mount):
        raise ValueError(f'The replay directory {ROOT} is outside the mounted workspace {mount}.')
    check = '\n'.join([
        'printf "%s  /usr/bin/ngspice\\n" "$1" | sha256sum -c -',
        'test "$OMP_THREAD_LIMIT" = 1',
        'test -d "$SPICE_SCRIPTS"',
        'startup_files=$(ls -A "$SPICE_SCRIPTS")',
        'test -z "$startup_files"',
        'emulator=/opt/finfet-qemu/usr/bin/qemu-x86_64',
        '"$emulator" --version | grep -F "qemu-x86_64 version 10.0.13 ("',
        '"$emulator" -cpu Haswell-noTSX /usr/bin/ngspice --version | grep -F "ngspice-44.2 :"',
    ])
    subprocess.run(['docker', 'exec', '-e', 'LC_ALL=C', container, 'sh', '-ec', check,
                    'verify-runtime', NG_SHA256], check=True)
    return mount


@contextmanager
def case_lock(folder):
    import fcntl
    # A kernel lock releases even after an interrupted or killed host process.
    # Lock the stable directory inode so future attempts never unlink a held lock.
    descriptor = os.open(folder, os.O_RDONLY)
    try:
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError(f'Another replay is processing {folder}') from exc
        if (folder / 'active.lock').exists():
            raise RuntimeError(f'An older runner marked {folder} active. Check that process before retrying.')
        yield
    finally:
        os.close(descriptor)


def simulate(spec, args, mount):
    receiver, current = spec
    folder = case_dir(receiver, current, args.stop_ns)
    folder.mkdir(parents=True, exist_ok=True)
    with case_lock(folder):
        if (folder / 'run.json').exists():
            meta, _ = read_case(folder)
            if (meta['receiver'], meta['input_nA'], meta['t_stop_ns']) != (receiver, current, args.stop_ns):
                raise ValueError(f'Cached case identity differs from requested settings: {folder}')
            print(f'Reverified {folder.name}', flush=True)
            return

        # Fresh same-depth working directory preserves ../../includes and isolates
        # any orphaned docker exec process or trace from a failed previous attempt.
        attempt = Path(tempfile.mkdtemp(prefix=f'.{folder.name}-attempt-', dir=folder.parent))
        (attempt / 'case.cir').write_text(deck_text(receiver, current, args.stop_ns))
        cmd = ['docker', 'exec', '-e', 'LC_ALL=C', '-w', '/sweep/' + attempt.relative_to(mount).as_posix(),
               args.container, '/opt/finfet-qemu/usr/bin/qemu-x86_64', '-cpu', 'Haswell-noTSX',
               '/usr/bin/ngspice', '-b', '-n', 'case.cir']
        print(f'Running {folder.name} in {attempt}', flush=True)
        with (attempt / 'spice.log').open('wb') as log:
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
        pack_completed(attempt, receiver, current, args.stop_ns, rc)

        # Retain residual files from legacy/interrupted runs as evidence. Publish
        # run.json last so a reader only sees a case after its trace and log exist.
        published = ('case.cir', 'spice.log', 'trace.xor', 'run.json')
        leftovers = [folder / name for name in (*published, 'trace.txt', 'run.json.tmp')
                     if (folder / name).exists()]
        if leftovers:
            previous = Path(tempfile.mkdtemp(prefix=f'.{folder.name}-previous-', dir=folder.parent))
            for path in leftovers:
                path.replace(previous / path.name)
        for name in published:
            (attempt / name).replace(folder / name)
        attempt.rmdir()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--currents', type=float, nargs='+', default=CURRENTS)
    parser.add_argument('--receivers', nargs='+', choices=('ac','static'), default=('ac','static'))
    parser.add_argument('--stop-ns', type=float, default=25)
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--container', default='besrour-sweep-442')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('The number of worker jobs must be positive.')
    cases = [(r, i) for i in dict.fromkeys(args.currents) for r in dict.fromkeys(args.receivers)]
    try:
        for r, i in cases:
            validate_case(r, i, args.stop_ns)
    except ValueError as exc:
        parser.error(str(exc))
    check_inputs()
    mount = verify_runtime(args.container)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        list(pool.map(lambda case: simulate(case,args,mount), cases))


if __name__ == '__main__':
    main()
